//! Magnetic CIF, by the magnetic dictionary of the IUCr (`cif_mag.dic`): operations with time
//! reversal, and moments in μ_B along unit vectors parallel to the axes, in a cell that holds the
//! whole magnetic structure, in the cell of the OG setting, or modulated.

pub(crate) mod superspace;

use std::collections::BTreeMap;
use std::fmt::Write as _;

use braggfit_engine::{
    EngineError, FourierMoment, Magnetic, MagneticAtom, MagneticFormFactor, Moments, Phase,
    RadialTerm, operation, space_group,
};
use braggfit_io::cif::{Table, Word, name, tables, with_esd, words};
use braggfit_magnetic::{Fourth, Operation};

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
const OG_CENTRING: &str = "_space_group_symop_magn_og_centering_xyz";
const OG_WAVE: &str = "_space_group_magn_og_wavevector_kxkykz";
const MODULATED: [&str; 4] = [
    "_space_group_symop_magn_ssg_",
    "_cell_wave_vector_",
    "_atom_site_moment_fourier_",
    "_atom_site_fourier_wave_vector_",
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

    /// The tables of the atoms as they are but for the `occupancies`.
    fn atoms(&self, occupancies: &BTreeMap<String, f64>) -> String {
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
                let label = row.iter().zip(&table.names);
                let label = label.clone().find(|(_, name)| *name == "_atom_site_label");
                let occupancy = label.and_then(|(word, _)| occupancies.get(word.1));
                let row = row
                    .iter()
                    .zip(&table.names)
                    .map(|((is_quoted, word), name)| match (occupancy, is_quoted) {
                        (Some(own), _) if name == "_atom_site_occupancy" => own.to_string(),
                        (_, false) => (*word).to_owned(),
                        (_, true) if word.contains(['\n', '\'']) => format!("\n;{word}\n;\n"),
                        (_, true) => format!("'{word}'"),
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

fn along(row: [i32; 3], v: [f64; 3]) -> f64 {
    (0..3).map(|j| f64::from(row[j]) * v[j]).sum()
}

pub(crate) fn after(second: &Operation, first: &Operation) -> Operation {
    let turned = |row: [i32; 3]| -> [i32; 3] {
        [0, 1, 2].map(|j| (0..3).map(|k| row[k] * first.rotation[k][j]).sum())
    };
    let fourth = |own: &Fourth| {
        let mut made = Fourth {
            index: turned(own.index),
            waves: vec![0; own.waves.len()],
            translation: along(own.index, first.translation) + own.translation,
        };
        for (factor, given) in own.waves.iter().zip(&first.extra) {
            for (value, entry) in made.index.iter_mut().zip(given.index) {
                *value += factor * entry;
            }
            for (value, entry) in made.waves.iter_mut().zip(&given.waves) {
                *value += factor * entry;
            }
            made.translation += f64::from(*factor) * given.translation;
        }
        made
    };
    Operation {
        rotation: second.rotation.map(turned),
        translation: [0, 1, 2]
            .map(|i| along(second.rotation[i], first.translation) + second.translation[i]),
        reverses_time: first.reverses_time != second.reverses_time,
        extra: second.extra.iter().map(fourth).collect(),
    }
}

pub(crate) fn determinant(m: &[[i32; 3]; 3]) -> i32 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn is_identity(own: &Operation) -> bool {
    own.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        && own.translation.iter().all(|t| is_near(*t, NEAR))
        && !own.reverses_time
        && own.extra.iter().enumerate().all(|(i, own)| {
            own.index == [0; 3] && own.sign(i) == Some(1) && is_near(own.translation, NEAR)
        })
}

fn is_near(between: f64, tolerance: f64) -> bool {
    (between - between.round()).abs() < tolerance
}

/// Whether an operation puts the atom at `xyz` on itself or on its like in another cell.
fn keeps(own: &Operation, xyz: [f64; 3]) -> bool {
    landing(own, xyz).iter().all(|n| is_near(*n, NEAR))
}

/// From the atom to where the operation puts it, in cells.
fn landing(own: &Operation, xyz: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|i| along(own.rotation[i], xyz) + own.translation[i] - xyz[i])
}

/// The mean of what the operations that keep the atom at `xyz` make of its moment, which goes with
/// cos(2π`wave`·n) from cell to cell.
fn kept(
    all: &[Operation],
    wave: [f64; 3],
    lengths: [f64; 3],
    xyz: [f64; 3],
    moment: [f64; 3],
) -> [f64; 3] {
    let (mut sum, mut count) = ([0.0; 3], 0.0);
    for own in all.iter().filter(|own| keeps(own, xyz)) {
        let cells = landing(own, xyz).map(f64::round);
        let sign = f64::from(determinant(&own.rotation))
            * if own.reverses_time { -1.0 } else { 1.0 }
            * turn(wave, cells);
        let part = [0, 1, 2].map(|i| moment[i] / lengths[i]);
        for (i, sum) in sum.iter_mut().enumerate() {
            *sum += sign * along(own.rotation[i], part) * lengths[i];
        }
        count += 1.0;
    }
    sum.map(|sum| sum / count)
}

/// cos(2πk·t).
fn turn(wave: [f64; 3], translation: [f64; 3]) -> f64 {
    let phase: f64 = (0..3).map(|i| wave[i] * translation[i]).sum();
    (std::f64::consts::TAU * phase).cos()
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
/// The notes leave out [`Phase::cif_notes`].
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
    let made = if superspace::is_modulated(block) {
        let (made, own) = superspace::read(phase, block)?;
        notes.extend(own);
        made
    } else {
        let made = structure(phase, block)?;
        if made.magnetic.is_none() {
            notes.push("every moment is zero: there is no magnetic structure".to_owned());
        }
        made
    };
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

/// Operations and centring translations, as the engine takes them, and the wave vector by which the
/// translations of the OG setting turn the moments.
struct Group {
    generators: Vec<String>,
    all: Vec<Operation>,
    wave: [f64; 3],
}

fn parsed(all: &[String]) -> Result<Vec<Operation>, String> {
    let parse = |text: &String| match Operation::parse(text) {
        Ok(own) if own.extra.is_empty() => Ok(own),
        Ok(_) => Err(format!("{text}: more than three coordinates")),
        Err(error) => Err(error.to_string()),
    };
    all.iter().map(parse).collect()
}

fn group(block: &Block<'_, '_>) -> Result<Group, String> {
    let list = |item: &str| -> Result<Vec<String>, String> {
        let own = block.values(item)?;
        Ok(own.into_iter().map(str::to_owned).collect())
    };
    let (mut generators, mut centrings) = (list(OPERATION)?, list(CENTRING)?);
    let mut wave = [0.0; 3];
    let is_og = !block.values(OG_CENTRING)?.is_empty();
    if is_og || (centrings.is_empty() && block.has(OG_WAVE)) {
        if !is_og {
            return Err(format!(
                "{OG_WAVE} without the centring translations of the OG setting ({OG_CENTRING})"
            ));
        }
        if !centrings.is_empty() {
            return Err("centring translations of the BNS and of the OG setting".to_owned());
        }
        wave = og_wave(block)?;
        for text in list(OG_CENTRING)? {
            let own = parsed(std::slice::from_ref(&text))?.remove(0);
            let cosine = turn(wave, own.translation);
            if cosine.abs() < 1.0 - NEAR {
                return Err(format!(
                    "the translation {text} neither keeps nor reverses the moments by the wave \
                     vector {wave:?}"
                ));
            }
            let sign = if cosine < 0.0 { "-1" } else { "+1" };
            let plain = text.trim_end_matches(",+1").trim_end_matches(",1");
            centrings.push(format!("{plain},{sign}"));
        }
    }
    let all = products(OPERATION, parsed(&generators)?, parsed(&centrings)?)?;
    generators.extend(centrings);
    Ok(Group {
        generators,
        all,
        wave,
    })
}

/// "[0 0 1/2]", in quotes or not.
fn og_wave(block: &Block<'_, '_>) -> Result<[f64; 3], String> {
    let at = (block.words.iter()).position(|word| name(word).as_deref() == Some(OG_WAVE));
    let at = at.ok_or_else(|| {
        format!(
            "the OG setting needs its wave vector ({OG_WAVE}): it tells which translations \
                 reverse the moments"
        )
    })?;
    let mut text = String::new();
    for word in &block.words[at + 1..] {
        text += word.1;
        text.push(' ');
        if word.0 || !text.starts_with('[') || text.contains(']') {
            break;
        }
    }
    let parts = text.split(|c: char| c.is_whitespace() || "[](),;".contains(c));
    let number = |part: &str| -> Option<f64> {
        let (top, bottom) = part.split_once('/').unwrap_or((part, "1"));
        let value = with_esd(top)?[0] / bottom.parse::<f64>().ok()?;
        value.is_finite().then_some(value)
    };
    let found: Option<Vec<f64>> = parts.filter(|part| !part.is_empty()).map(number).collect();
    let wave = found.and_then(|own| <[f64; 3]>::try_from(own).ok());
    let wave = wave.ok_or_else(|| format!("{OG_WAVE} is {}, not three numbers", text.trim()))?;
    if wave.iter().any(|k| !is_near(2.0 * k, NEAR)) {
        return Err(format!(
            "{OG_WAVE} is {}: a cell neither keeps nor reverses the moments",
            text.trim()
        ));
    }
    Ok(wave.map(|k| (2.0 * k).round() / 2.0))
}

/// Every operation with every centring translation.
fn products(
    item: &str,
    own: Vec<Operation>,
    centrings: Vec<Operation>,
) -> Result<Vec<Operation>, String> {
    if own.is_empty() {
        return Err(format!(
            "the operations of the magnetic group are needed ({item}): its name alone does not \
             say them"
        ));
    }
    if !own.iter().any(is_identity) {
        return Err(format!(
            "{item} lists no identity without time reversal, so it is not the whole group"
        ));
    }
    if centrings.is_empty() {
        return Ok(own);
    }
    let pairs = centrings
        .iter()
        .flat_map(|t| own.iter().map(move |own| after(t, own)));
    Ok(pairs.collect())
}

/// The atoms in the space group of the operations, and the cell. Of `occupancies` those of the file
/// are replaced.
fn phase_of(
    phase: &str,
    block: &Block<'_, '_>,
    all: &[Operation],
    occupancies: &BTreeMap<String, f64>,
) -> Result<(Phase, [f64; 6]), EngineError> {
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
    text += &block.atoms(occupancies);
    Ok((Phase::from_cif_text(phase, text.into())?, cell))
}

/// By atom, along the axes of the crystal.
fn moments(block: &Block<'_, '_>) -> Result<Vec<(String, [f64; 3])>, String> {
    let labels = block.values(LABEL)?;
    let mut columns = Vec::new();
    for item in COMPONENTS {
        let column = block.values(item)?;
        if column.len() != labels.len() {
            return Err(format!(
                "the moments are needed along the axes of the crystal ({item}); Cartesian and \
                 spherical components are not read"
            ));
        }
        columns.push(column);
    }
    let mut found: Vec<(String, [f64; 3])> = Vec::new();
    for (row, label) in labels.iter().enumerate() {
        let mut moment = [0.0; 3];
        for (i, value) in moment.iter_mut().enumerate() {
            *value = number(&format!("{} of {label}", COMPONENTS[i]), columns[i][row])?;
        }
        if size(moment) == 0.0 {
            continue;
        }
        if found.iter().any(|(own, _)| own == label) {
            return Err(format!("{label} has two moments"));
        }
        found.push(((*label).to_owned(), moment));
    }
    Ok(found)
}

fn structure(phase: &str, block: &Block<'_, '_>) -> Result<Phase, EngineError> {
    if let Some(start) = MODULATED.iter().find(|start| block.has(start)) {
        return Err(refuse(format!(
            "a modulation ({start}…) without the operations of its superspace group"
        )));
    }
    let Group {
        generators,
        all,
        wave,
    } = group(block).map_err(refuse)?;
    let (mut made, [a, b, c, ..]) = phase_of(phase, block, &all, &BTreeMap::new())?;
    let sites = made.sites();
    let mut atoms: Vec<MagneticAtom> = Vec::new();
    for (label, moment) in moments(block).map_err(refuse)? {
        let site = (sites.iter().find(|site| site.label == label)).ok_or_else(|| {
            refuse(format!(
                "{label} has a moment and is no atom of the structure"
            ))
        })?;
        let allowed = kept(&all, wave, [a, b, c], site.xyz, moment);
        let off = [0, 1, 2].map(|i| allowed[i] - moment[i]);
        if size(off) > ASTRAY * size(moment) {
            return Err(refuse(format!(
                "the operations that keep {label} in its place do not keep its moment"
            )));
        }
        atoms.push(MagneticAtom {
            name: free_name(&label, &atoms),
            site: label,
            image: "x,y,z".to_owned(),
            form_factor: constant(),
            multipoles: Vec::new(),
            moments: vec![FourierMoment {
                real: allowed,
                imaginary: [0.0; 3],
            }],
            form: braggfit_engine::MomentForm::Components,
        });
    }
    if !atoms.is_empty() {
        made.magnetic = Some(Magnetic {
            nuclear: true,
            waves: vec![wave],
            operations: generators,
            moments: Moments::Atoms(atoms),
        });
    }
    Ok(made)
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

    /// Layers of parallel moments, up and down in turn, in a cell of one layer.
    fn og() -> String {
        TWO.replace(
            "3 -y+1/2,x+1/2,z+1/2,-1\n4 y+1/2,-x+1/2,z+1/2,-1",
            "3 -y,x,z,+1\n4 y,-x,z,+1\n_space_group_magn.OG_wavevector_kxkykz [0 0 1/2]\nloop_
_space_group_symop_magn_OG_centering.id\n_space_group_symop_magn_OG_centering.xyz
1 x,y,z\n2 x,y,z+1",
        )
    }

    #[test]
    fn the_translations_of_the_og_setting_reverse_moments_by_its_wave_vector() {
        let quoted = og().replace("[0 0 1/2]", "'[0.0, 0.0, 0.5]'");
        for text in [og(), quoted] {
            let magnetic = made(&text).phase.magnetic.unwrap();
            assert_eq!(magnetic.waves, [[0.0, 0.0, 0.5]]);
            assert_eq!(magnetic.operations[4..], ["x,y,z,+1", "x,y,z+1,-1"]);
            let Moments::Atoms(atoms) = &magnetic.moments else {
                panic!()
            };
            assert!((atoms[0].moments[0].real[2] - 4.6).abs() < 1e-12);
        }
        // An operation that puts an atom into the next cell keeps its moment only if it reverses it.
        let halfway = og().replace("Mn1 Mn 0 0 0", "Mn1 Mn 0 0 0.5");
        let turned = |item: &str| halfway.replace("4 y,-x,z,+1", &format!("4 y,-x,z,+1\n{item}"));
        let mirror = "5 x,y,-z,+1\n6 -x,-y,-z,+1\n7 -y,x,-z,+1\n8 y,-x,-z,+1";
        assert!(told(&turned(mirror)).contains("do not keep its moment"));
        let reversed = mirror.replace("+1", "-1");
        assert!(made(&turned(&reversed)).phase.magnetic.is_some());
    }

    #[test]
    fn an_og_setting_that_does_not_say_all_is_refused() {
        for (from, to, words) in [
            (
                "_space_group_magn.OG_wavevector_kxkykz [0 0 1/2]\n",
                "",
                "needs its wave vector",
            ),
            ("[0 0 1/2]", "[0 0 1/3]", "neither keeps nor reverses"),
            ("[0 0 1/2]", "[0 1/2]", "not three numbers"),
            ("2 x,y,z+1", "2 x,y,z+1/2", "neither keeps nor reverses"),
            ("OG_centering", "other", "without the centring translations"),
        ] {
            let said = told(&og().replace(from, to));
            assert!(said.contains(words), "{to}: {said}");
        }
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
            (
                "magn_operation.xyz",
                "magn_ssg_operation.algebraic",
                "_cell_wave_vector_x is missing",
            ),
            (
                "_cell_length_c",
                "_cell_wave_vector.x 0.2\n_cell_length_c",
                "without the operations of its superspace group",
            ),
            ("1 x,y,z,+1\n2 -x,-y,z,+1\n", "", "not the whole group"),
        ] {
            let said = told(&TWO.replace(from, to));
            assert!(said.contains(words), "{to}: {said}");
        }
        assert!(!is_magnetic(
            "data_a\n_cell_length_a 4\n# _atom_site_moment.label\n"
        ));
    }
}
