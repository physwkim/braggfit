//! Which of the equivalent reflections FullProf lists, found by calculations with the program: some
//! of its rules ask that one alone.

use crate::engine::strain::Rotation;

fn image(hkl: [i32; 3], rotation: &Rotation) -> [i32; 3] {
    std::array::from_fn(|j| (0..3).map(|i| hkl[i] * rotation[i][j]).sum())
}

/// Whether FullProf lists the reflection by these indices rather than by equivalent ones; it lists
/// h k l and -h -k -l once. `rotations` are all of the Laue class. `None` if its choice for the
/// setting is not known.
#[must_use]
pub fn is_listed(hkl: [i32; 3], rotations: &[Rotation]) -> Option<bool> {
    let [h, k, l] = hkl;
    let maps_to = |indices| rotations.iter().any(|r| image([1, 2, 4], r) == indices);
    let hexagonal = maps_to([2, -3, 4]);
    let first = |a: i32, b: i32| a > 0 || (a == 0 && b >= 0);
    Some(match rotations.len() {
        2 => l > 0 || (l == 0 && first(h, k)),
        4 if maps_to([1, -2, -4]) => h >= 0 && first(l, k),
        4 if maps_to([-1, 2, -4]) => k >= 0 && first(l, h),
        4 if maps_to([-1, -2, 4]) => l >= 0 && first(k, h),
        8 if maps_to([-1, 2, 4]) && maps_to([1, -2, 4]) => h >= 0 && k >= 0 && l >= 0,
        8 | 12 if maps_to([-1, -2, 4]) && (hexagonal || maps_to([-2, 1, 4])) => {
            l >= 0 && h >= 0 && (k > 0 || (h == 0 && k == 0))
        }
        6 if hexagonal && l == 0 => h > 0 && k >= 0,
        6 if hexagonal => l > 0 && ((h >= 0 && k >= 0) || (k < 0 && h > -k)),
        12 if hexagonal && maps_to([2, 1, -4]) => h >= 0 && k >= 0 && (l > 0 || (l == 0 && h >= k)),
        12 if hexagonal && maps_to([2, 1, 4]) => h >= k && k >= 0 && (k > 0 || l >= 0),
        16 if maps_to([-2, 1, 4]) => h >= k && k >= 0 && l >= 0,
        24 if hexagonal => h >= k && k >= 0 && l >= 0,
        24 => l >= 0 && ((h > l && k >= l) || (h == k && k == l)),
        48 => h >= k && k >= l && l >= 0,
        _ => return None,
    })
}

/// The one of the equivalent reflections that FullProf lists. `None` where that is not known.
#[must_use]
pub fn listed_image(hkl: [i32; 3], rotations: &[Rotation]) -> Option<[i32; 3]> {
    let mut images = rotations.iter().map(|rotation| image(hkl, rotation));
    images.find(|&image| is_listed(image, rotations) == Some(true))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine::strain::tests::laue_classes;

    #[test]
    fn one_of_the_equivalent_reflections_is_listed() {
        const FAR: i32 = 4;
        for class in laue_classes() {
            let rotations = &class.rotations;
            let mut known = 0;
            for h in -FAR..=FAR {
                for [k, l] in (-FAR..=FAR).flat_map(|k| (-FAR..=FAR).map(move |l| [k, l])) {
                    let hkl = [h, k, l];
                    if hkl == [0; 3] {
                        continue;
                    }
                    if is_listed(hkl, rotations).is_none() {
                        assert_eq!(listed_image(hkl, rotations), None);
                        continue;
                    }
                    known += 1;
                    let mut images: Vec<_> = rotations.iter().map(|r| image(hkl, r)).collect();
                    images.sort_unstable();
                    images.dedup();
                    images.retain(|own| is_listed(*own, rotations) == Some(true));
                    assert_eq!(
                        images,
                        listed_image(hkl, rotations).into_iter().collect::<Vec<_>>()
                    );
                    assert_eq!(images.len(), 1, "{} {hkl:?}", class.name);
                }
            }
            assert!(
                known == 0 || known == (2 * FAR + 1).pow(3) - 1,
                "{}",
                class.name
            );
        }
    }
}
