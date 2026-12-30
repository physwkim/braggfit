//! Space groups given as a list of operations instead of a symbol.

use phasesmith_crystallography::{CrystalSystem, Rational, SpaceGroup, SymmetryOperation};
use phasesmith_io::SpaceGroupInfo;

use crate::engine::{EngineError, Lattice, Phase, displacement, unsupported, upstream};

/// 48 rotations with the four points of a face-centred lattice.
const LARGEST: usize = 192;
/// Denominators of the translations in the International Tables.
const DENOMINATORS: [i64; 7] = [1, 2, 3, 4, 6, 8, 12];
/// Lets 0.333 stand for 1/3.
const ROUNDING: f64 = 5.0e-4;
const COORDINATE_TOLERANCE: f64 = 1.0e-4;
/// U_ij (Å²) of a CIF are taken to be rounded to this.
const TENSOR_ROUNDING: f64 = 1.0e-4;

type Rotation = [[i32; 3]; 3];

/// From `x+1/2, -y, z`, in either case, with or without `SYMM` in front.
pub fn parse_operation(text: &str) -> Result<SymmetryOperation, EngineError> {
    let (rotation, translation) = read_operation(text)?;
    operation(rotation, translation)
}

/// The rotation by rows and the translation as it is written, whole cells included.
pub(crate) fn read_operation(text: &str) -> Result<(Rotation, [f64; 3]), EngineError> {
    let refuse = || unsupported(format!("{text:?} is not a symmetry operation"));
    let compact: String = text
        .to_ascii_lowercase()
        .trim_start()
        .trim_start_matches("symm")
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect();
    let rows: Vec<&str> = compact.split(',').collect();
    let rows: [&str; 3] = rows.try_into().map_err(|_| refuse())?;
    let mut rotation = [[0; 3]; 3];
    let mut translation = [0.0; 3];
    for (i, row) in rows.into_iter().enumerate() {
        let signed = row.replace('-', "+-");
        let mut parts = signed.split('+');
        // Nothing stands before a leading sign.
        if signed.starts_with('+') {
            parts.next();
        }
        for part in parts {
            let (sign, bare) = match part.strip_prefix('-') {
                Some(bare) => (-1, bare),
                None => (1, part),
            };
            if let Some(axis) = ["x", "y", "z"].iter().position(|axis| *axis == bare) {
                rotation[i][axis] += sign;
            } else {
                translation[i] += f64::from(sign) * number(bare).ok_or_else(refuse)?;
            }
        }
    }
    Ok((rotation, translation))
}

fn number(text: &str) -> Option<f64> {
    let plain = |text: &str| {
        let digits = text.chars().all(|c| c.is_ascii_digit() || c == '.');
        digits.then(|| text.parse::<f64>().ok()).flatten()
    };
    let value = match text.split_once('/') {
        Some((top, bottom)) => plain(top)? / plain(bottom)?,
        None => plain(text)?,
    };
    value.is_finite().then_some(value)
}

/// From a matrix, by rows, and a translation in fractions of the cell; 0.333 is 1/3.
pub fn operation(
    rotation: [[i32; 3]; 3],
    translation: [f64; 3],
) -> Result<SymmetryOperation, EngineError> {
    let mut exact = [Rational::zero(); 3];
    for (exact, given) in exact.iter_mut().zip(translation) {
        let nearest = DENOMINATORS.into_iter().find_map(|d| {
            let top = (given * d as f64).round();
            ((given - top / d as f64).abs() <= ROUNDING).then_some((top as i64, d))
        });
        let (top, bottom) = nearest.ok_or_else(|| {
            unsupported(format!(
                "translation {given} of a symmetry operation is no multiple of 1/8 or 1/12"
            ))
        })?;
        *exact = Rational::new(top, bottom).map_err(upstream)?;
    }
    SymmetryOperation::new(rotation, exact).map_err(upstream)
}

/// The inversion at the origin.
pub fn inversion() -> Result<SymmetryOperation, EngineError> {
    operation([[-1, 0, 0], [0, -1, 0], [0, 0, -1]], [0.0; 3])
}

/// The translations of a lattice P, A, B, C, I, F or R (obverse, hexagonal axes).
pub fn centring(lattice: char) -> Result<Vec<SymmetryOperation>, EngineError> {
    const THIRD: f64 = 1.0 / 3.0;
    let vectors: &[[f64; 3]] = match lattice.to_ascii_uppercase() {
        'P' => &[],
        'A' => &[[0.0, 0.5, 0.5]],
        'B' => &[[0.5, 0.0, 0.5]],
        'C' => &[[0.5, 0.5, 0.0]],
        'I' => &[[0.5; 3]],
        'F' => &[[0.0, 0.5, 0.5], [0.5, 0.0, 0.5]],
        'R' => &[[2.0 * THIRD, THIRD, THIRD]],
        _ => return Err(unsupported(format!("no lattice {lattice:?}"))),
    };
    (vectors.iter())
        .map(|vector| operation([[1, 0, 0], [0, 1, 0], [0, 0, 1]], *vector))
        .collect()
}

/// The smallest space group with these operations: products and the identity may be left out.
pub fn space_group(generators: &[SymmetryOperation]) -> Result<SpaceGroup, EngineError> {
    let mut operations = vec![SymmetryOperation::identity()];
    let mut next = 0;
    while next < operations.len() {
        for generator in generators {
            let product = operations[next].compose(*generator).map_err(upstream)?;
            if !operations.contains(&product) {
                operations.push(product);
            }
        }
        if operations.len() > LARGEST {
            return Err(unsupported(format!(
                "the symmetry operations generate more than {LARGEST}: they belong to no space \
                 group"
            )));
        }
        next += 1;
    }
    SpaceGroup::new(operations).map_err(upstream)
}

/// As a list for readers has them, who count from the identity; the group itself sorts them.
#[must_use]
pub fn identity_first(group: &SpaceGroup) -> Vec<SymmetryOperation> {
    let mut operations = group.operations().to_vec();
    operations.sort_by_key(|own| *own != SymmetryOperation::identity());
    operations
}

/// The Hermann-Mauguin symbol of a setting. For a monoclinic group the tables that we have give
/// the one of the first cell choice, such as P 21/c where this one is P 21/n.
#[must_use]
pub fn setting_symbol(own: &SpaceGroupInfo) -> String {
    let glide = match own.setting.as_str() {
        "b1" | "-b3" => 'c',
        "b2" | "-b2" => 'n',
        "b3" | "-b1" => 'a',
        _ => return own.hm_symbol.clone(),
    };
    let lattice = own.hall_symbol.trim_start_matches('-').chars().next();
    let rest = own.hm_symbol.chars().skip(1);
    let rest = rest.map(|c| if c == 'c' { glide } else { c });
    lattice.into_iter().chain(rest).collect()
}

/// The translations of the lattice other than those by whole cells.
#[must_use]
pub fn centring_vectors(group: &SpaceGroup) -> Vec<[f64; 3]> {
    let identity = SymmetryOperation::identity();
    (group.operations().iter())
        .filter(|own| own.rotation() == identity.rotation() && **own != identity)
        .map(|own| own.translation().map(Rational::as_f64))
        .collect()
}

/// A point the inversion turns into itself: the origin if it is one.
#[must_use]
pub fn inversion_centre(group: &SpaceGroup) -> Option<[f64; 3]> {
    // Operations are sorted, so the translation 0 comes first.
    (group.operations().iter())
        .find(|own| own.rotation() == [[-1, 0, 0], [0, -1, 0], [0, 0, -1]])
        .map(|own| own.translation().map(|t| 0.5 * t.as_f64()))
}

fn determinant(r: &Rotation) -> i32 {
    r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0])
}

fn turn(r: &Rotation, v: [i32; 3]) -> [i32; 3] {
    r.map(|row| (0..3).map(|k| row[k] * v[k]).sum())
}

/// Symmetry of the diffraction pattern. A trigonal class on hexagonal axes tells `-3m1` from
/// `-31m`; on rhombohedral ones it is `-3m`.
#[must_use]
pub fn laue_class(group: &SpaceGroup) -> &'static str {
    let mut proper: Vec<Rotation> = (group.rotations().iter())
        .map(|r| r.map(|row| row.map(|v| v * determinant(r))))
        .collect();
    proper.sort_unstable();
    proper.dedup();
    match (group.crystal_system(), proper.len()) {
        (CrystalSystem::Triclinic, _) => "-1",
        (CrystalSystem::Monoclinic, _) => "2/m",
        (CrystalSystem::Orthorhombic, _) => "mmm",
        (CrystalSystem::Tetragonal, 4) => "4/m",
        (CrystalSystem::Tetragonal, _) => "4/mmm",
        (CrystalSystem::Trigonal, 3) => "-3",
        (CrystalSystem::Trigonal, _) => {
            let trace = |r: &Rotation| r[0][0] + r[1][1] + r[2][2];
            let of_trace = |wanted| proper.iter().filter(move |r| trace(r) == wanted);
            let along_c = of_trace(0).all(|r| turn(r, [0, 0, 1]) == [0, 0, 1]);
            let along_a = of_trace(-1).any(|r| turn(r, [1, 0, 0]) == [1, 0, 0]);
            match (along_c, along_a) {
                (false, _) => "-3m",
                (true, true) => "-3m1",
                (true, false) => "-31m",
            }
        }
        (CrystalSystem::Hexagonal, 6) => "6/m",
        (CrystalSystem::Hexagonal, _) => "6/mmm",
        (CrystalSystem::Cubic, 12) => "m-3",
        (CrystalSystem::Cubic, _) => "m-3m",
    }
}

impl Phase {
    #[must_use]
    pub fn space_group(&self) -> &SpaceGroup {
        &self.structure.space_group
    }

    /// What [`Self::set_symmetry`] was given; nothing for the group of the CIF.
    #[must_use]
    pub fn symmetry(&self) -> &[String] {
        &self.symmetry
    }

    /// Gives the phase the smallest space group with these operations (`x+1/2, -y, z`) and lattices
    /// (`C`), or without any that of its CIF. Cell and displacements have to obey it.
    pub fn set_symmetry(&mut self, generators: &[String]) -> Result<(), EngineError> {
        let group = if generators.is_empty() {
            Self::from_cif_text(&self.name, self.cif().clone())?
                .structure
                .space_group
        } else {
            let mut operations = Vec::new();
            for text in generators {
                let mut letters = text.trim().chars();
                match (letters.next(), letters.next()) {
                    (Some(lattice), None) => operations.extend(centring(lattice)?),
                    _ => operations.push(parse_operation(text)?),
                }
            }
            space_group(&operations)?
        };
        self.set_space_group(group)?;
        self.symmetry = generators.to_vec();
        Ok(())
    }

    fn set_space_group(&mut self, group: SpaceGroup) -> Result<(), EngineError> {
        let cell = self.structure.cell;
        Lattice::new(group.clone(), cell)
            .map_err(|error| unsupported(format!("{}: {error}", self.name)))?;
        for site in &self.structure.sites {
            let Some(tensor) = &site.anisotropic_displacement else {
                continue;
            };
            let given = tensor.u_cif_angstrom2;
            let xyz = site.fractional_xyz;
            let projector = displacement::projector(&group, xyz, cell, COORDINATE_TOLERANCE)?;
            let allowed = displacement::apply(&projector, given);
            if (allowed.iter().zip(given)).any(|(a, b)| (a - b).abs() > TENSOR_ROUNDING) {
                return Err(unsupported(format!(
                    "{}/{}: the symmetry of the site does not allow its displacement tensor",
                    self.name, site.site_id
                )));
            }
        }
        self.structure.space_group = group;
        Ok(())
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use phasesmith_io::space_group_settings_for_cell;
    use phasesmith_workflows::SiteCoordinateModel;

    use super::*;
    use crate::engine::model::unit_cell;

    /// Every setting PhaseSmith knows, once.
    pub(crate) fn settings() -> Vec<SpaceGroupInfo> {
        let cells = [
            [7.0, 7.0, 7.0, 90.0, 90.0, 90.0],
            [7.0, 7.0, 9.0, 90.0, 90.0, 120.0],
        ];
        let all = cells.map(|cell| space_group_settings_for_cell(unit_cell(cell)).unwrap());
        let by_symbol: BTreeMap<_, _> = (all.into_iter().flatten())
            .map(|info| (info.hall_symbol.clone(), info))
            .collect();
        by_symbol.into_values().collect()
    }

    fn text(operation: &SymmetryOperation) -> String {
        let row = |i: usize| {
            let t = operation.translation()[i];
            let mut row = format!("{}/{}", t.numerator(), t.denominator());
            for (axis, factor) in ["x", "Y", "z"].iter().zip(operation.rotation()[i]) {
                match factor {
                    1 => row += &format!(" + {axis}"),
                    -1 => row += &format!(" - {axis}"),
                    _ => {}
                }
            }
            row
        };
        format!("{}, {}, {}", row(0), row(1), row(2))
    }

    /// Few operations that generate the group, found without the code under test.
    fn generators(group: &SpaceGroup) -> Vec<SymmetryOperation> {
        let mut chosen = Vec::new();
        let mut reached = BTreeSet::from([SymmetryOperation::identity()]);
        for own in group.operations().iter().rev() {
            if reached.contains(own) {
                continue;
            }
            chosen.push(*own);
            reached.insert(*own);
            loop {
                let products: BTreeSet<_> = (reached.iter())
                    .flat_map(|a| chosen.iter().map(|b| a.compose(*b).unwrap()))
                    .filter(|product| !reached.contains(product))
                    .collect();
                if products.is_empty() {
                    break;
                }
                reached.extend(products);
            }
        }
        chosen
    }

    #[test]
    fn a_few_written_operations_give_every_known_setting() {
        let settings = settings();
        // The 530 of the table; three pairs of settings of Ccce are the same operations.
        assert_eq!(settings.len(), 527);
        let numbers: BTreeSet<_> = settings.iter().map(|info| info.number).collect();
        assert_eq!(numbers.len(), 230);
        for info in &settings {
            let known = &info.space_group;
            let written: Vec<_> = (generators(known).iter())
                .map(|own| parse_operation(&text(own)).unwrap())
                .collect();
            let made = space_group(&written).unwrap();
            assert_eq!(
                made.operations(),
                known.operations(),
                "{}",
                info.hall_symbol
            );
            assert_eq!(made.crystal_system(), known.crystal_system());
            assert_eq!(made.metric_constraints(), known.metric_constraints());
        }
    }

    /// Multiplicity and absence from the definitions, in floating point: the orbit of hkl, and
    /// the sum of the phases of the operations that leave hkl as it is.
    fn reflection(group: &SpaceGroup, hkl: [i32; 3]) -> (usize, bool) {
        let mut orbit = BTreeSet::new();
        let (mut re, mut im) = (0.0, 0.0);
        for own in group.operations() {
            let r = own.rotation();
            let image: [i32; 3] =
                std::array::from_fn(|k| (0..3).map(|i| hkl[i] * r[i][k]).sum::<i32>());
            orbit.insert(image);
            orbit.insert(image.map(|h| -h));
            if image == hkl {
                let turns: f64 = (0..3)
                    .map(|i| f64::from(hkl[i]) * own.translation()[i].as_f64())
                    .sum();
                re += (std::f64::consts::TAU * turns).cos();
                im += (std::f64::consts::TAU * turns).sin();
            }
        }
        (orbit.len(), f64::hypot(re, im) < 1.0e-9)
    }

    #[test]
    fn multiplicities_and_absences_of_every_setting() {
        for info in settings() {
            let made = space_group(&generators(&info.space_group)).unwrap();
            for h in -3..=3 {
                for k in -3..=3 {
                    for l in 0..=6 {
                        let hkl = [h, k, l];
                        if hkl == [0; 3] {
                            continue;
                        }
                        let family = made.reflection_family(hkl, true).unwrap();
                        let absent = made.is_systematically_absent(hkl).unwrap();
                        assert_eq!(
                            (family.multiplicity, absent),
                            reflection(&info.space_group, hkl),
                            "{} {hkl:?}",
                            info.hall_symbol
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn free_coordinates_of_every_setting() {
        let points = [
            [0.0, 0.0, 0.0],
            [0.5, 0.5, 0.5],
            [0.25, 0.25, 0.25],
            [0.0, 0.5, 0.0],
            [0.5, 0.0, 0.0],
            [1.0 / 3.0, 2.0 / 3.0, 0.25],
            [0.13, 0.0, 0.0],
            [0.0, 0.0, 0.13],
            [0.13, 0.13, 0.0],
            [0.13, 0.13, 0.13],
            [0.13, 0.26, 0.25],
            [0.13, 0.29, 0.37],
        ];
        for info in settings() {
            let made = space_group(&generators(&info.space_group)).unwrap();
            for xyz in points {
                let model = SiteCoordinateModel::new(&made, xyz, 1.0e-4).unwrap();
                // The number of free directions is the mean trace of the site symmetry.
                let (mut trace, mut order) = (0, 0);
                for own in info.space_group.operations() {
                    let image = own.apply_fractional(xyz);
                    let same = |(a, b): (&f64, &f64)| (a - b - (a - b).round()).abs() < 1.0e-6;
                    if image.iter().zip(&xyz).all(same) {
                        let r = own.rotation();
                        trace += r[0][0] + r[1][1] + r[2][2];
                        order += 1;
                    }
                }
                let free = model.basis().len() / 3;
                assert_eq!(free as i32 * order, trace, "{} {xyz:?}", info.hall_symbol);
            }
        }
    }

    #[test]
    fn laue_classes_of_every_setting() {
        for info in settings() {
            // Ranges of the group numbers in the International Tables, volume A.
            let expected: &[&str] = match info.number {
                1..=2 => &["-1"],
                3..=15 => &["2/m"],
                16..=74 => &["mmm"],
                75..=88 => &["4/m"],
                89..=142 => &["4/mmm"],
                143..=148 => &["-3"],
                149 | 151 | 153 | 157 | 159 | 162 | 163 => &["-31m"],
                155 | 160 | 161 | 166 | 167 => &["-3m1", "-3m"],
                149..=167 => &["-3m1"],
                168..=176 => &["6/m"],
                177..=194 => &["6/mmm"],
                195..=206 => &["m-3"],
                _ => &["m-3m"],
            };
            let found = laue_class(&info.space_group);
            assert!(expected.contains(&found), "{}: {found}", info.hall_symbol);
        }
    }

    #[test]
    fn lattice_and_inversion_come_as_operations() {
        // Fm-3m as FullProf lists it: the operations of 432 without lattice and inversion.
        let mut list = centring('F').unwrap();
        list.push(inversion().unwrap());
        for text in ["SYMM -Y, X, Z", "z,x,y"] {
            list.push(parse_operation(text).unwrap());
        }
        let group = space_group(&list).unwrap();
        assert_eq!(group.operations().len(), 192);
        assert_eq!(centring_vectors(&group).len(), 3);
        assert_eq!(inversion_centre(&group), Some([0.0; 3]));
        assert_eq!(laue_class(&group), "m-3m");
        for lattice in "PABCIFR".chars() {
            let group = space_group(&centring(lattice).unwrap()).unwrap();
            let points = [1, 2, 2, 2, 2, 4, 3]["PABCIFR".find(lattice).unwrap()];
            assert_eq!(group.operations().len(), points);
            assert_eq!(centring_vectors(&group).len(), points - 1);
            assert_eq!(inversion_centre(&group), None);
        }
        assert!(centring('X').is_err());
    }

    #[test]
    fn numbers_of_a_table() {
        let row = operation([[0, -1, 0], [1, -1, 0], [0, 0, 1]], [0.0, 0.0, 0.333]).unwrap();
        assert_eq!(row, parse_operation("-y, x-y, 1/3+z").unwrap());
        assert_eq!(row, parse_operation("-y, -y+x, z-0.6667").unwrap());
        assert!(operation([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0, 0.0, 0.33]).is_err());
    }

    #[test]
    fn what_is_no_operation_is_refused() {
        for text in [
            "",
            "x,y",
            "x,y,z,x",
            "x,y,",
            "x,y,w",
            "x,x,z",
            "x,y,z+",
            "x,y,1/0",
            "x,y,z--1/2",
        ] {
            assert!(parse_operation(text).is_err(), "{text:?}");
        }
        // A rotation of infinite order.
        let shear = parse_operation("x+y,y,z").unwrap();
        assert!(space_group(&[shear]).is_err());
    }

    fn general() -> Phase {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/engine/data/general.cif");
        Phase::from_cif("p", path.as_ref()).unwrap()
    }

    #[test]
    fn a_phase_takes_a_group_its_cell_allows() {
        let mut phase = general();
        let list = ["1/2-x,-y,1/2+z", "-x,1/2+y,1/2-z"].map(|text| parse_operation(text).unwrap());
        let group = space_group(&list).unwrap();
        assert_eq!(&group, phase.space_group());
        let fourfold = space_group(&[parse_operation("-y,x,z").unwrap()]).unwrap();
        assert!(phase.set_space_group(fourfold).is_err());
        assert_eq!(&group, phase.space_group());
        let monoclinic = space_group(&list[1..]).unwrap();
        phase.set_space_group(monoclinic.clone()).unwrap();
        assert_eq!(&monoclinic, phase.space_group());
    }
}
