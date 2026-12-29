use braggfit_engine::Image;

/// Distances that `SADI` and `SAME` say are equal.
#[derive(Default)]
pub(super) struct Equal {
    distances: Vec<[Image; 2]>,
    /// Two of them and the deviation of their difference.
    links: Vec<(usize, usize, f64)>,
}

impl Equal {
    pub(super) fn link(&mut self, one: [Image; 2], other: [Image; 2], sigma: f64) {
        let (one, other) = (self.place(one), self.place(other));
        if one != other {
            self.links.push((one, other, sigma));
        }
    }

    fn place(&mut self, ends: [Image; 2]) -> usize {
        let turned = [ends[1].clone(), ends[0].clone()];
        let known = (self.distances.iter()).position(|own| *own == ends || *own == turned);
        known.unwrap_or_else(|| {
            self.distances.push(ends);
            self.distances.len() - 1
        })
    }

    /// Every two that are equal, directly or through others, each pair once. What follows through
    /// others is as weak as the weakest step on the best way.
    pub(super) fn pairs(mut self) -> Vec<([[Image; 2]; 2], f64)> {
        self.links.sort_by(|a, b| a.2.total_cmp(&b.2));
        let mut groups: Vec<Vec<usize>> = (0..self.distances.len()).map(|i| vec![i]).collect();
        let mut found = Vec::new();
        for (one, other, sigma) in self.links {
            let group = |of: usize| groups.iter().position(|group| group.contains(&of));
            let (Some(first), Some(second)) = (group(one), group(other)) else {
                continue;
            };
            if first == second {
                continue;
            }
            let joined = std::mem::take(&mut groups[second]);
            for &one in &groups[first] {
                for &other in &joined {
                    let (one, other) = (one.min(other), one.max(other));
                    let pair = [one, other].map(|i| self.distances[i].clone());
                    found.push((pair, sigma));
                }
            }
            groups[first].extend(joined);
        }
        found
    }
}
