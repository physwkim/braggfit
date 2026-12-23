//! Maps on a grid in the format that the programs for structures share, MRC/CCP4 2014: Cheng et
//! al., J. Struct. Biol. 192 (2015) 146.

const HEADER: usize = 1024;

/// A whole cell in little-endian 32-bit floats. `values` run fastest along a, then b; `cell` is in Å
/// and degrees. A `title` beyond 80 characters is cut.
///
/// # Panics
///
/// If `values` are not as many as `size` says.
#[must_use]
pub fn mrc(cell: [f64; 6], size: [usize; 3], values: &[f32], title: &str) -> Vec<u8> {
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
    let title: Vec<u8> = (title.chars().take(80))
        .map(|c| if c.is_ascii() { c as u8 } else { b'?' })
        .collect();
    let label = &mut file[4 * 56..][..80];
    label.fill(b' ');
    label[..title.len()].copy_from_slice(&title);
    file.extend(values.iter().flat_map(|value| value.to_le_bytes()));
    file
}

#[cfg(test)]
mod tests {
    use super::mrc;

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
