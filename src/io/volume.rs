//! Maps on a grid in the format that the programs for structures share, MRC/CCP4 2014 (Cheng et
//! al., J. Struct. Biol. 192 (2015) 146), and as the text of GSAS, which VESTA reads.

mod read;

pub use read::Volume;

const HEADER: usize = 1024;

/// By the ending of the file, or `None` for one that is no map; values, cell and title as for
/// [`mrc`].
#[must_use]
pub fn volume(
    ending: &str,
    cell: [f64; 6],
    size: [usize; 3],
    values: &[f32],
    title: &str,
) -> Option<Vec<u8>> {
    match ending {
        "ccp4" | "map" | "mrc" => Some(mrc(cell, size, values, title)),
        "grd" => Some(grd(cell, size, values, title).into_bytes()),
        _ => None,
    }
}

fn ascii(title: &str) -> String {
    let own = title.chars().take(80);
    own.map(|c| match c {
        ' '..='~' => c,
        _ => '?',
    })
    .collect()
}

/// As in the manual of VESTA 3 (17.4.2): title, cell, numbers of points, then the values, which run
/// fastest along c, then b. Those of f32 are kept to the last bit.
fn grd(cell: [f64; 6], size: [usize; 3], values: &[f32], title: &str) -> String {
    assert_eq!(values.len(), size.iter().product::<usize>());
    let [a, b, c, alpha, beta, gamma] = cell;
    let [nx, ny, nz] = size;
    let mut text = format!(
        "{}\n{a:.6} {b:.6} {c:.6} {alpha:.6} {beta:.6} {gamma:.6}\n{nx} {ny} {nz}\n",
        ascii(title)
    );
    for x in 0..nx {
        for y in 0..ny {
            let line = (0..nz).map(|z| format!("{:.8e}", values[(z * ny + y) * nx + x]));
            text += &line.collect::<Vec<_>>().join(" ");
            text.push('\n');
        }
    }
    text
}

/// What is read of a .grd file, in the order of the file.
#[derive(Clone, Debug, PartialEq)]
pub struct Grid {
    pub cell: [f64; 6],
    pub size: [usize; 3],
    pub values: Vec<f32>,
}

impl Grid {
    pub fn parse(text: &str) -> Result<Self, String> {
        fn row<T: std::str::FromStr, const N: usize>(line: Option<&str>) -> Option<[T; N]> {
            let words = line?.split_whitespace().map(str::parse);
            words.collect::<Result<Vec<T>, _>>().ok()?.try_into().ok()
        }
        let mut lines = text.lines().skip(1);
        let cell = row(lines.next()).ok_or("line 2 is not a cell")?;
        let size: [usize; 3] = row(lines.next()).ok_or("line 3 has no three numbers of points")?;
        let values = lines.flat_map(str::split_whitespace).map(str::parse);
        let values: Vec<f32> = (values.collect::<Result<_, _>>())
            .map_err(|_| "a value of the map is not a number".to_owned())?;
        let count = size.iter().try_fold(1usize, |all, n| all.checked_mul(*n));
        if count != Some(values.len()) || values.is_empty() {
            return Err(format!("{} values are not {size:?} points", values.len()));
        }
        Ok(Self { cell, size, values })
    }
}

/// A whole cell in little-endian 32-bit floats. `values` run fastest along a, then b; `cell` is in Å
/// and degrees. A `title` beyond 80 characters is cut.
///
/// # Panics
///
/// If `values` are not as many as `size` says.
fn mrc(cell: [f64; 6], size: [usize; 3], values: &[f32], title: &str) -> Vec<u8> {
    assert_eq!(values.len(), size.iter().product::<usize>());
    let count = values.len().max(1) as f64;
    let mean = values.iter().map(|v| f64::from(*v)).sum::<f64>() / count;
    let square = |v: &f32| (f64::from(*v) - mean).powi(2);
    let rms = (values.iter().map(square).sum::<f64>() / count).sqrt();
    let low = values.iter().copied().fold(f32::INFINITY, f32::min);
    let high = values.iter().copied().fold(f32::NEG_INFINITY, f32::max);

    let mut file = vec![0; HEADER];
    // Words count from 1, as in the description of the format.
    let mut put = |word: usize, bytes: [u8; 4]| file[4 * (word - 1)..][..4].copy_from_slice(&bytes);
    let int = |n: usize| (n as i32).to_le_bytes();
    for (i, n) in size.into_iter().enumerate() {
        put(1 + i, int(n));
        put(8 + i, int(n));
        put(17 + i, int(i + 1));
    }
    put(4, int(2));
    for (i, value) in cell.into_iter().enumerate() {
        put(11 + i, (value as f32).to_le_bytes());
    }
    for (word, value) in [(20, low), (21, high), (22, mean as f32), (55, rms as f32)] {
        put(word, value.to_le_bytes());
    }
    put(23, int(1));
    put(28, int(20140));
    put(53, *b"MAP ");
    put(54, [0x44, 0x44, 0, 0]);
    put(56, int(1));
    let title = ascii(title);
    let label = &mut file[4 * 56..][..80];
    label.fill(b' ');
    label[..title.len()].copy_from_slice(title.as_bytes());
    file.extend(values.iter().flat_map(|value| value.to_le_bytes()));
    file
}

#[cfg(test)]
mod tests {
    use super::{Grid, mrc, volume};

    #[test]
    fn a_text_map_runs_fastest_along_c_and_keeps_every_bit() {
        let cell = [4.0, 5.0, 6.0, 90.0, 100.0, 120.0];
        let at = |x: usize, y: usize, z: usize| (x * 100 + y * 10 + z) as f32 / 7.0 - 1.0e-9;
        let mut values = Vec::new();
        for z in 0..4 {
            for y in 0..3 {
                values.extend((0..2).map(|x| at(x, y, z)));
            }
        }
        let file = volume("grd", cell, [2, 3, 4], &values, "e/Å³\nmap").unwrap();
        let text = String::from_utf8(file).unwrap();
        let mut lines = text.lines();
        assert_eq!(lines.next(), Some("e/???map"));
        assert_eq!(
            lines.next(),
            Some("4.000000 5.000000 6.000000 90.000000 100.000000 120.000000")
        );
        assert_eq!(lines.next(), Some("2 3 4"));
        let read: Vec<f32> = (lines.flat_map(str::split_whitespace))
            .map(|own| own.parse().unwrap())
            .collect();
        let mut known = Vec::new();
        for x in 0..2 {
            for y in 0..3 {
                known.extend((0..4).map(|z| at(x, y, z)));
            }
        }
        assert_eq!(read, known);
        let own = Grid::parse(&text).unwrap();
        assert_eq!((own.cell, own.size, own.values), (cell, [2, 3, 4], known));
        assert!(Grid::parse(&text.replace("2 3 4", "2 3 5")).is_err());
        assert!(Grid::parse("title\n1 2 3\n").is_err());
        assert!(volume("txt", cell, [2, 3, 4], &values, "").is_none());
    }

    #[test]
    fn every_word_is_where_the_format_has_it() {
        let values: Vec<f32> = (0..24).map(|i| i as f32).collect();
        let cell = [4.0, 5.0, 6.0, 90.0, 100.0, 120.0];
        let file = mrc(cell, [2, 3, 4], &values, "a map in e/Å³");
        assert_eq!(file.len(), 1024 + 4 * 24);
        let word = |n: usize| -> [u8; 4] { file[4 * (n - 1)..][..4].try_into().unwrap() };
        let int = |n| i32::from_le_bytes(word(n));
        let real = |n| f32::from_le_bytes(word(n));
        assert_eq!([1, 2, 3].map(int), [2, 3, 4]);
        assert_eq!(int(4), 2);
        assert_eq!([5, 6, 7].map(int), [0; 3]);
        assert_eq!([8, 9, 10].map(int), [2, 3, 4]);
        let read = [11, 12, 13, 14, 15, 16].map(real);
        assert_eq!(read, cell.map(|v| v as f32));
        assert_eq!([17, 18, 19].map(int), [1, 2, 3]);
        assert_eq!([20, 21, 22].map(real), [0.0, 23.0, 11.5]);
        assert_eq!([23, 24].map(int), [1, 0]);
        assert_eq!(&file[208..216], b"MAP \x44\x44\0\0");
        // The variance of 0 to n - 1 is (n² - 1) / 12.
        assert!((real(55) - (575.0f32 / 12.0).sqrt()).abs() < 1.0e-5);
        assert_eq!(&file[224..238], b"a map in e/?? ");
        assert_eq!(real(257 + 7), 7.0);
    }
}
