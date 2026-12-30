//! Maps that other programs wrote, among them those of maximum entropy.

use super::Grid;

/// One cell, without the points at its far ends. The values run fastest along a, then b.
#[derive(Clone, Debug, PartialEq)]
pub struct Volume {
    /// Å and degrees.
    pub cell: [f64; 6],
    pub size: [usize; 3],
    pub values: Vec<f32>,
}

const MOST: usize = 1 << 25;
/// How far equivalent points may be apart, in the largest value.
const SAME: f32 = 1.0e-4;

impl Volume {
    pub const ENDINGS: [&str; 6] = ["pgrid", "ggrid", "grd", "ccp4", "map", "mrc"];

    /// By the ending of the file.
    pub fn read(ending: &str, bytes: &[u8]) -> Result<Self, String> {
        let read = match ending {
            "pgrid" | "ggrid" => vesta(bytes),
            "ccp4" | "map" | "mrc" => mrc(bytes),
            "grd" => {
                Grid::parse(&crate::io::decoded(bytes.to_vec())).map(|grid| Self::of_text(&grid))
            }
            _ => Err(format!("a map ends in one of {:?}", Self::ENDINGS)),
        }?;
        if read.values.iter().any(|value| !value.is_finite()) {
            return Err("a value of the map is not a number".into());
        }
        if !is_cell(read.cell) {
            return Err(format!("{:?} is no cell", read.cell));
        }
        if read.size.iter().any(|n| *n < 2) {
            return Err(format!("{:?} points are no map", read.size));
        }
        Ok(read)
    }

    fn of_text(grid: &Grid) -> Self {
        let [nx, ny, nz] = grid.size;
        let mut values = Vec::with_capacity(grid.values.len());
        for z in 0..nz {
            for y in 0..ny {
                values.extend((0..nx).map(|x| grid.values[(x * ny + y) * nz + z]));
            }
        }
        Self {
            cell: grid.cell,
            size: grid.size,
            values,
        }
    }
}

fn is_cell([a, b, c, angles @ ..]: [f64; 6]) -> bool {
    let is_edge = |edge: f64| edge > 0.0 && edge.is_finite();
    let [x, y, z] = angles.map(|angle| angle.to_radians().cos());
    let is_angle = |angle: f64| angle > 0.0 && angle < 180.0;
    [a, b, c].into_iter().all(is_edge)
        && angles.into_iter().all(is_angle)
        && 1.0 - x * x - y * y - z * z + 2.0 * x * y * z > 0.0
}

struct Words<'a> {
    bytes: &'a [u8],
    is_big: bool,
}

impl Words<'_> {
    /// Counted from 0.
    fn at(&self, n: usize) -> Result<[u8; 4], String> {
        let own = self.bytes.get(4 * n..4 * n + 4);
        let own = own.ok_or("the file of the map ends too early")?;
        let own: [u8; 4] = own.try_into().expect("four bytes");
        Ok(match self.is_big {
            true => [own[3], own[2], own[1], own[0]],
            false => own,
        })
    }

    fn int(&self, n: usize) -> Result<i32, String> {
        self.at(n).map(i32::from_le_bytes)
    }

    fn real(&self, n: usize) -> Result<f32, String> {
        self.at(n).map(f32::from_le_bytes)
    }

    fn ints<const N: usize>(&self, first: usize) -> Result<[i32; N], String> {
        let mut own = [0; N];
        for (i, value) in own.iter_mut().enumerate() {
            *value = self.int(first + i)?;
        }
        Ok(own)
    }

    fn cell(&self, first: usize) -> Result<[f64; 6], String> {
        let mut cell = [0.0; 6];
        for (i, value) in cell.iter_mut().enumerate() {
            *value = f64::from(self.real(first + i)?);
        }
        Ok(cell)
    }

    fn reals(&self, first: usize, count: usize) -> Result<Vec<f32>, String> {
        if self.bytes.len() / 4 < first + count {
            return Err("the file of the map ends too early".into());
        }
        (first..first + count).map(|n| self.real(n)).collect()
    }
}

fn sizes(points: [i32; 3]) -> Result<[usize; 3], String> {
    let size = points.map(|n| usize::try_from(n).unwrap_or(0));
    let count = size.iter().try_fold(1usize, |all, n| all.checked_mul(*n));
    match count {
        Some(1..=MOST) => Ok(size),
        _ => Err(format!("{points:?} points: 1 to {MOST} in all are read")),
    }
}

/// .pgrid and .ggrid as in the manual of VESTA 3 (18.4).
fn vesta(bytes: &[u8]) -> Result<Volume, String> {
    let words = Words {
        bytes,
        is_big: false,
    };
    if words.int(0)? != 3 {
        return Err("no .pgrid or .ggrid file of version 3".into());
    }
    let [is_periodic, is_list, each, dimension] = words.ints(24)?;
    if (each, dimension) != (1, 3) {
        return Err(format!(
            "{each} values at a point of {dimension} dimensions: one at a point in space is read"
        ));
    }
    let size = sizes(words.ints(28)?)?;
    let cell = words.cell(32)?;
    let values = match is_list {
        0 => words.reals(38, size.iter().product())?,
        1 => unfolded(&words, size, words.int(31)?)?,
        _ => return Err(format!("a .pgrid file of kind {is_list} is not known")),
    };
    let whole = Volume { cell, size, values };
    Ok(match is_periodic {
        0 => without_ends(&whole),
        _ => whole,
    })
}

/// The points at 1 are those at 0.
fn without_ends(whole: &Volume) -> Volume {
    let [nx, ny, _] = whole.size;
    let size = whole.size.map(|n| n.saturating_sub(1));
    let mut values = Vec::with_capacity(size.iter().product());
    for z in 0..size[2] {
        for y in 0..size[1] {
            let row = (z * ny + y) * nx;
            values.extend_from_slice(&whole.values[row..row + size[0]]);
        }
    }
    Volume {
        size,
        values,
        ..*whole
    }
}

/// Of the points that symmetry makes unlike, each with its number.
fn unfolded(words: &Words<'_>, size: [usize; 3], count: i32) -> Result<Vec<f32>, String> {
    let points = size.map(|n| i64::try_from(n).expect("a size is small"));
    let [motions, is_centred, lattice] = words.ints::<3>(38)?;
    let known = (1..=192).contains(&motions) && (1..=192).contains(&lattice);
    if !known {
        return Err("the symmetry of the map is not readable".into());
    }
    let [motions, lattice] = [motions as usize, lattice as usize];
    let signs: &[i64] = match is_centred {
        0 => &[1],
        _ => &[1, -1],
    };
    let after = 41 + 12 * motions;
    let mut shifts = Vec::new();
    for i in 0..lattice {
        shifts.push(words.ints::<3>(after + 3 * i)?.map(i64::from));
    }
    let mut all: Vec<Turn> = Vec::new();
    for i in 0..motions {
        let own: [i32; 12] = words.ints(41 + 12 * i)?;
        // In steps of the grid; the rotation is written column by column.
        let mut turns = [[0; 3]; 3];
        for (row, turned) in turns.iter_mut().enumerate() {
            for (column, value) in turned.iter_mut().enumerate() {
                let steps = i64::from(own[3 * column + row]) * points[row];
                if steps % points[column] != 0 {
                    return Err("the points of the map do not have the symmetry it is of".into());
                }
                *value = steps / points[column];
            }
        }
        for sign in signs {
            for shift in &shifts {
                let to = |row: usize| sign * i64::from(own[9 + row]) + shift[row];
                all.push((turns.map(|row| row.map(|v| sign * v)), [0, 1, 2].map(to)));
            }
        }
    }
    let count = usize::try_from(count).unwrap_or(0);
    let first = after + 3 * lattice;
    if words.bytes.len() / 4 < first + 2 * count {
        return Err("the file of the map ends too early".into());
    }
    let mut listed = Vec::with_capacity(count);
    for n in 0..count {
        let index = i64::from(words.int(first + 2 * n)?);
        listed.push((index, words.real(first + 2 * n + 1)?));
    }
    // The manual numbers the points in rows of nVox, a file that VESTA brings along in rows with
    // the point at 1 as well.
    [0, 1]
        .iter()
        .find_map(|more| spread(&listed, &all, points, points.map(|n| n + more)))
        .ok_or_else(|| "the points of the map with their symmetry do not make one cell".into())
}

type Turn = ([[i64; 3]; 3], [i64; 3]);

/// All points of the cell, or nothing if one is left without a value or gets two.
fn spread(
    listed: &[(i64, f32)],
    motions: &[Turn],
    points: [i64; 3],
    rows: [i64; 3],
) -> Option<Vec<f32>> {
    let most = listed
        .iter()
        .fold(0.0f32, |most, (_, value)| most.max(value.abs()));
    let mut values = vec![f32::NAN; points.iter().product::<i64>() as usize];
    for (index, value) in listed {
        if !(0..rows.iter().product()).contains(index) {
            return None;
        }
        let at = [
            index % rows[0],
            index / rows[0] % rows[1],
            index / (rows[0] * rows[1]),
        ];
        for (turns, shift) in motions {
            let to: [i64; 3] = std::array::from_fn(|i| {
                let turned: i64 = turns[i].iter().zip(at).map(|(r, x)| r * x).sum();
                (turned + shift[i]).rem_euclid(points[i])
            });
            let own = &mut values[((to[2] * points[1] + to[1]) * points[0] + to[0]) as usize];
            if (*own - value).abs() > SAME * most {
                return None;
            }
            *own = *value;
        }
    }
    values.iter().all(|value| !value.is_nan()).then_some(values)
}

/// MRC/CCP4 2014, of values that are 32-bit floats and cover the cell.
fn mrc(bytes: &[u8]) -> Result<Volume, String> {
    let is_big = bytes.get(212) == Some(&0x11);
    let words = Words { bytes, is_big };
    let extent = sizes(words.ints(0)?)?;
    if words.int(3)? != 2 {
        return Err("a map of 32-bit floats (mode 2) is read".into());
    }
    let start = words.ints::<3>(4)?.map(i64::from);
    let size = sizes(words.ints(7)?)?;
    let cell = words.cell(10)?;
    let mut axes = words.ints::<3>(16)?;
    if axes == [0; 3] {
        axes = [1, 2, 3];
    }
    let mut sorted = axes;
    sorted.sort_unstable();
    if sorted != [1, 2, 3] {
        return Err(format!("{axes:?} are no axes of a map"));
    }
    let axes = axes.map(|axis| axis as usize - 1);
    let before = usize::try_from(words.int(23)?).unwrap_or(0);
    if before % 4 != 0 {
        return Err("the head of the map has no whole number of words".into());
    }
    let read = words.reals(super::HEADER / 4 + before / 4, extent.iter().product())?;
    let mut values = vec![f32::NAN; size.iter().product()];
    let mut own = read.into_iter();
    for section in 0..extent[2] {
        for row in 0..extent[1] {
            for column in 0..extent[0] {
                let mut at = [0; 3];
                for (i, n) in [column, row, section].into_iter().enumerate() {
                    let axis = axes[i];
                    at[axis] = (start[i] + n as i64).rem_euclid(size[axis] as i64) as usize;
                }
                let value = own.next().expect("as many values as points");
                values[(at[2] * size[1] + at[1]) * size[0] + at[0]] = value;
            }
        }
    }
    match values.iter().any(|value| value.is_nan()) {
        true => Err("the map does not cover the cell, or a value is not a number".into()),
        false => Ok(Volume { cell, size, values }),
    }
}

#[cfg(test)]
mod tests {
    use super::super::volume;
    use super::Volume;

    const CELL: [f64; 6] = [4.0, 5.0, 6.0, 90.0, 100.0, 120.0];

    fn made() -> Volume {
        Volume {
            cell: CELL,
            size: [2, 3, 4],
            values: (0..24).map(|i| i as f32 / 7.0).collect(),
        }
    }

    fn head(kinds: [i32; 2], size: [i32; 3], count: i32) -> Vec<u8> {
        let mut file: Vec<u8> = [3i32, 0, 0, 0]
            .iter()
            .flat_map(|v| v.to_le_bytes())
            .collect();
        file.extend([b' '; 80]);
        let ints = [&kinds[..], &[1, 3], &size, &[count]].concat();
        file.extend(ints.iter().flat_map(|v| v.to_le_bytes()));
        file.extend(CELL.iter().flat_map(|v| (*v as f32).to_le_bytes()));
        file
    }

    #[test]
    fn what_was_written_is_read_again() {
        let own = made();
        for ending in ["ccp4", "map", "mrc", "grd"] {
            let file = volume(ending, own.cell, own.size, &own.values, "own").unwrap();
            assert_eq!(Volume::read(ending, &file).unwrap(), own, "{ending}");
            assert!(Volume::read(ending, &file[..file.len() - 40]).is_err());
        }
        let titled = b"e/\xc5\n1 1 1 90 90 90\n2 2 2\n1 2 3 4 5 6 7 8\n";
        assert_eq!(Volume::read("grd", titled).unwrap().size, [2; 3]);
        assert!(Volume::read("txt", b"").is_err());
        assert!(Volume::read("mrc", b"").is_err());
        assert!(Volume::read("grd", b"a\n1 1 1 90 90 90\n1 1 1\nnan\n").is_err());
        for cell in ["nan 1 1 90 90 90", "0 1 1 90 90 90", "1 1 1 90 90 180"] {
            let file = format!("a\n{cell}\n2 2 2\n1 2 3 4 5 6 7 8\n");
            assert!(Volume::read("grd", file.as_bytes()).is_err(), "{cell}");
        }
    }

    /// Sections along b, rows along c, one section later than the origin, big-endian.
    #[test]
    fn an_mrc_file_has_its_axes_and_its_start_in_any_order() {
        let own = made();
        let [nx, ny, nz] = own.size;
        let mut file = volume("mrc", own.cell, own.size, &own.values, "").unwrap();
        let mut put = |word: usize, v: i32| {
            file[4 * word..][..4].copy_from_slice(&v.to_le_bytes());
        };
        for (word, v) in [(0, 2), (1, 4), (2, 3), (6, 1), (16, 1), (17, 3), (18, 2)] {
            put(word, v);
        }
        file.truncate(1024);
        for y in 0..ny {
            for z in 0..nz {
                for x in 0..nx {
                    let value = own.values[(z * ny + (y + 1) % ny) * nx + x];
                    file.extend(value.to_le_bytes());
                }
            }
        }
        assert_eq!(Volume::read("map", &file).unwrap(), own);
        for word in file.chunks_mut(4) {
            word.reverse();
        }
        file[212] = 0x11;
        assert_eq!(Volume::read("map", &file).unwrap(), own);
    }

    #[test]
    fn a_general_grid_loses_the_points_it_has_twice() {
        let own = made();
        let mut file = head([0, 0], [3, 4, 5], 60);
        for z in 0..5 {
            for y in 0..4 {
                for x in 0..3 {
                    let value: f32 = own.values[((z % 4) * 3 + y % 3) * 2 + x % 2];
                    file.extend(value.to_le_bytes());
                }
            }
        }
        assert_eq!(Volume::read("ggrid", &file).unwrap(), own);
    }

    /// A twofold screw along c with a centre at the origin, of which half is written.
    #[test]
    fn the_unique_points_of_a_periodic_grid_give_all() {
        let size = [2, 3, 4];
        let value = |x: i32, y: i32, z: i32| {
            let images = [[x, y, z], [-x, -y, z + 2], [-x, -y, -z], [x, y, -z - 2]];
            let index =
                |[x, y, z]: [i32; 3]| (z.rem_euclid(4) * 3 + y.rem_euclid(3)) * 2 + x.rem_euclid(2);
            images.map(index).into_iter().min().unwrap()
        };
        let mut own = made();
        let mut unique = Vec::new();
        for i in 0..24 {
            let least = value(i % 2, i / 2 % 3, i / 6);
            own.values[i as usize] = least as f32;
            if least == i {
                unique.push(i);
            }
        }
        let mut file = head([1, 1], size, unique.len() as i32);
        let motions = [
            [2, 1, 1],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [0, 0, 0],
            [-1, 0, 0],
            [0, -1, 0],
            [0, 0, 1],
            [0, 0, 2],
            [0, 0, 0],
        ];
        file.extend(motions.iter().flatten().flat_map(|v: &i32| v.to_le_bytes()));
        let short = file;
        for more in [0, 1] {
            let mut file = short.clone();
            for i in &unique {
                let [x, y, z] = [i % 2, i / 2 % 3, i / 6];
                let index = (z * (3 + more) + y) * (2 + more) + x;
                file.extend(index.to_le_bytes());
                file.extend((*i as f32).to_le_bytes());
            }
            assert_eq!(Volume::read("pgrid", &file).unwrap(), own);
        }
        assert!(Volume::read("pgrid", &short).is_err());
        assert!(unique.len() < 24);
    }
}
