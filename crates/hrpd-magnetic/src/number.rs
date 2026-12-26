use crate::Operation;
use crate::modulated::{MOST_WAVES, half};
use crate::operation::among_waves;

/// Numbers the satellites hkl + Σ mᵢ·kᵢ by their orders mᵢ, the opposite orders by the opposite
/// number and the main reflections by 0. With one wave the number is the order.
#[derive(Clone, Debug, PartialEq)]
pub struct SatelliteNumbers {
    /// Of 1 and on; nothing with one wave.
    list: Vec<[i32; MOST_WAVES]>,
    /// Which of the list the symmetry takes to each other: the place of the first of them.
    sets: Vec<usize>,
    count: usize,
}

impl SatelliteNumbers {
    /// For orders whose absolute values add up to at most `order`, from the lowest sum on, and then
    /// those that `operations` take them to.
    pub fn new(operations: &[Operation], waves: usize, order: u32) -> Self {
        if waves <= 1 {
            return Self {
                list: Vec::new(),
                sets: Vec::new(),
                count: order as usize,
            };
        }
        let most = i32::try_from(order).unwrap_or(i32::MAX);
        let mut list = half(most, waves.min(MOST_WAVES));
        list.retain(|own| *own != [0; MOST_WAVES]);
        // The first wave before the second.
        list.sort_by_key(|own| (own.iter().map(|m| m.abs()).sum::<i32>(), own.map(|m| -m)));
        let turns: Vec<_> = (operations.iter())
            .map(|own| among_waves(&own.extra))
            .collect();
        let mut sets: Vec<usize> = (0..list.len()).collect();
        let mut next = 0;
        while next < list.len() {
            for turn in &turns {
                let own = list[next];
                let image: [i32; MOST_WAVES] =
                    std::array::from_fn(|j| (0..MOST_WAVES).map(|i| own[i] * turn[i][j]).sum());
                let opposite = image.map(|m| -m);
                let known = list
                    .iter()
                    .position(|own| *own == image || *own == opposite);
                let place = known.unwrap_or_else(|| {
                    let is_first = image.iter().find(|m| **m != 0) > Some(&0);
                    list.push(if is_first { image } else { opposite });
                    sets.push(list.len() - 1);
                    list.len() - 1
                });
                let (one, other) = (sets[next], sets[place]);
                let first = one.min(other);
                for set in &mut sets {
                    if *set == one || *set == other {
                        *set = first;
                    }
                }
            }
            next += 1;
        }
        let count = list.len();
        Self { list, sets, count }
    }

    /// The highest number.
    pub fn count(&self) -> usize {
        self.count
    }

    /// `None` for a number beyond the list, which with one wave has no end.
    pub fn orders(&self, number: i32) -> Option<[i32; MOST_WAVES]> {
        if self.list.is_empty() {
            return Some([number, 0, 0]);
        }
        match (number.unsigned_abs() as usize).checked_sub(1) {
            None => Some([0; MOST_WAVES]),
            Some(place) => (self.list.get(place)).map(|own| own.map(|m| number.signum() * m)),
        }
    }

    /// Itself and the further numbers whose satellites the symmetry takes to its own, the opposite
    /// ones left out.
    pub fn equivalent(&self, number: i32) -> Vec<i32> {
        let place = (number.unsigned_abs() as usize).checked_sub(1);
        let Some(set) = place.and_then(|place| self.sets.get(place)) else {
            return vec![number];
        };
        let others = (1..).zip(&self.sets);
        let others = others.filter(|(n, own)| *own == set && *n != number.abs());
        [number].into_iter().chain(others.map(|(n, _)| n)).collect()
    }

    pub fn number(&self, orders: [i32; MOST_WAVES]) -> Option<i32> {
        if self.list.is_empty() {
            return (orders[1..] == [0, 0]).then_some(orders[0]);
        }
        if orders == [0; MOST_WAVES] {
            return Some(0);
        }
        let opposite = orders.map(|m| -m);
        (1..).zip(&self.list).find_map(|(number, own)| match *own {
            own if own == orders => Some(number),
            own if own == opposite => Some(-number),
            _ => None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_wave_is_numbered_by_the_order() {
        let own = SatelliteNumbers::new(&[], 1, 3);
        assert_eq!(own.count(), 3);
        assert_eq!(own.orders(-5), Some([-5, 0, 0]));
        assert_eq!(own.number([-2, 0, 0]), Some(-2));
    }

    #[test]
    fn a_threefold_axis_adds_the_orders_it_leads_to() {
        let turn = "-x2,x1-x2,x3,-x4-x5,x4";
        let operations = [Operation::parse(turn).unwrap()];
        let alone = SatelliteNumbers::new(&[], 2, 1);
        assert_eq!((alone.count(), alone.number([1, 1, 0])), (2, None));
        let own = SatelliteNumbers::new(&operations, 2, 1);
        assert_eq!(own.count(), 3);
        for number in -3..=3 {
            assert_eq!(own.number(own.orders(number).unwrap()), Some(number));
        }
        assert_eq!(own.orders(1), Some([1, 0, 0]));
        assert_eq!(own.orders(3), Some([1, 1, 0]));
        assert_eq!(own.orders(4), None);
        assert_eq!(own.equivalent(-2), [-2, 1, 3]);
        assert_eq!(alone.equivalent(2), [2]);
        assert_eq!(own.orders(0), Some([0; 3]));
    }
}
