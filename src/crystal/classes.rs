//! The subgroups of a group that keep its cell, one of each class of conjugates.
//!
//! Every group of crystallography is soluble, so each subgroup has a normal one of prime index:
//! from the identity upwards all come by adding one operation at a time.

use std::collections::{BTreeMap, HashSet};

use serde::Serialize;

use crate::crystal::operations::Operations;
use crate::crystal::{CrystalError, refuse};

/// Operations of a group whose subgroups are looked for.
pub const LARGEST_GROUP: usize = 768;

type Set = Vec<u64>;
/// The operations of a subgroup and some that make it.
type Made = (Vec<usize>, Vec<usize>);

fn has(set: &[u64], own: usize) -> bool {
    set[own / 64] >> (own % 64) & 1 == 1
}

fn set(size: usize, members: impl IntoIterator<Item = usize>) -> Set {
    let mut made = vec![0; size.div_ceil(64)];
    for own in members {
        made[own / 64] |= 1 << (own % 64);
    }
    made
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Subgroup {
    /// Numbers of the operations of the group, the identity first.
    pub members: Vec<usize>,
    pub index: usize,
    /// How many subgroups the class has; a normal one is alone.
    pub conjugates: usize,
}

/// How a domain differs from the first one.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Relation {
    Same,
    TimeReversal,
    Antiphase,
    Inversion,
    Orientation,
}

impl Relation {
    #[must_use]
    pub fn word(self) -> &'static str {
        match self {
            Self::Same => "the first domain",
            Self::TimeReversal => "time reversal",
            Self::Antiphase => "antiphase",
            Self::Inversion => "inversion",
            Self::Orientation => "orientation",
        }
    }
}

/// The group with the products of its operations.
pub struct Whole<'a> {
    group: &'a Operations,
    /// `product[a][b]` is first b, then a.
    product: Vec<Vec<usize>>,
    inverse: Vec<usize>,
}

impl<'a> Whole<'a> {
    pub fn new(group: &'a Operations) -> Result<Self, CrystalError> {
        let size = group.size();
        if size > LARGEST_GROUP {
            return refuse(format!(
                "the group has {size} operations in its cell, and subgroups are looked for up to \
                 {LARGEST_GROUP}: take a smaller cell"
            ));
        }
        let product = group.products();
        let inverse = product.iter().map(|row| {
            let one = row.iter().position(|own| *own == 0);
            one.expect("a group has the inverse of each operation")
        });
        Ok(Self {
            inverse: inverse.collect(),
            group,
            product,
        })
    }

    fn conjugate(&self, by: usize, own: usize) -> usize {
        self.product[self.product[by][own]][self.inverse[by]]
    }

    /// All subgroups if no index is given, the group itself left out.
    #[must_use]
    pub fn subgroups(&self, index: Option<usize>) -> Vec<Subgroup> {
        let size = self.product.len();
        let wanted = |order: usize| match index {
            Some(index) => size == index * order,
            None => order < size,
        };
        let leads = |order: usize| index.is_none_or(|own| size.is_multiple_of(own * order));
        let mut seen: HashSet<Set> = HashSet::new();
        // By the number of operations.
        let mut open: BTreeMap<usize, Vec<Made>> = BTreeMap::new();
        let mut found = Vec::new();
        open.insert(1, vec![(vec![0], Vec::new())]);
        if wanted(1) {
            found.push(Subgroup {
                members: vec![0],
                index: size,
                conjugates: 1,
            });
        }
        while let Some((order, classes)) = open.pop_first() {
            for (members, makers) in classes {
                let within = set(size, members.iter().copied());
                let mut tried = within.clone();
                for next in 0..size {
                    if has(&tried, next) {
                        continue;
                    }
                    for own in &members {
                        let own = self.product[next][*own];
                        tried[own / 64] |= 1 << (own % 64);
                    }
                    let keeps = |own: &usize| has(&within, self.conjugate(next, *own));
                    if !makers.iter().all(keeps) {
                        continue;
                    }
                    let mut all = members.clone();
                    let mut power = next;
                    while !has(&within, power) {
                        all.extend(members.iter().map(|own| self.product[power][*own]));
                        power = self.product[power][next];
                    }
                    let times = all.len() / order;
                    let prime = (2..times).all(|own| !times.is_multiple_of(own));
                    if !prime || !leads(all.len()) || seen.contains(&set(size, all.iter().copied()))
                    {
                        continue;
                    }
                    let before = seen.len();
                    for by in 0..size {
                        seen.insert(set(size, all.iter().map(|own| self.conjugate(by, *own))));
                    }
                    if wanted(all.len()) {
                        let mut members = all.clone();
                        members.sort_unstable();
                        found.push(Subgroup {
                            members,
                            index: size / all.len(),
                            conjugates: seen.len() - before,
                        });
                    }
                    let mut makers = makers.clone();
                    makers.push(next);
                    open.entry(all.len()).or_default().push((all, makers));
                }
            }
        }
        found.sort_by_key(|own| own.index);
        found
    }

    /// For each left coset its simplest operation and what that makes of the first domain.
    #[must_use]
    pub fn cosets(&self, own: &Subgroup) -> Vec<(usize, Relation)> {
        let mut left: Vec<usize> = (0..self.product.len()).collect();
        let mut found = Vec::new();
        while let Some(first) = left.first() {
            let all = own.members.iter().map(|own| self.product[*first][*own]);
            let all: HashSet<usize> = all.collect();
            left.retain(|own| !all.contains(own));
            let simplest = all.into_iter().min_by_key(|own| {
                let relation = self.group.relation(*own);
                (relation, self.group.effort(*own), *own)
            });
            let simplest = simplest.expect("a coset has operations");
            found.push((simplest, self.group.relation(simplest)));
        }
        found.sort_by_key(|own| (own.1, own.0));
        found
    }

    /// A few of the members from which all others come.
    #[must_use]
    pub fn makers(&self, members: &[usize]) -> Vec<usize> {
        let size = self.product.len();
        let mut chosen: Vec<usize> = Vec::new();
        let mut made = vec![0];
        let mut known = set(size, [0]);
        let mut order: Vec<usize> = members.to_vec();
        order.sort_by_key(|own| (self.group.relation(*own), self.group.effort(*own), *own));
        // The turns first: with them come most of the others.
        order.reverse();
        for own in order {
            if has(&known, own) {
                continue;
            }
            chosen.push(own);
            let mut at = 0;
            while at < made.len() {
                for step in &chosen {
                    let next = self.product[*step][made[at]];
                    if !has(&known, next) {
                        known[next / 64] |= 1 << (next % 64);
                        made.push(next);
                    }
                }
                at += 1;
            }
        }
        chosen
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn classes(text: &str, index: Option<usize>) -> Vec<Subgroup> {
        let group = Operations::generated(text).unwrap();
        Whole::new(&group).unwrap().subgroups(index)
    }

    /// Numbers of the literature: classes of subgroups of the point groups, 32 geometric classes
    /// counted by hand for mmm and 4/mmm, and 33 and 98 of the full cubic group by class and in
    /// all.
    #[test]
    fn point_groups_have_their_subgroups() {
        let count = |text: &str| {
            let own = classes(text, None);
            let all: usize = own.iter().map(|own| own.conjugates).sum();
            (own.len() + 1, all + 1)
        };
        assert_eq!(count("-x,-y,-z"), (2, 2));
        assert_eq!(count("-x,-y,z; x,-y,-z; -x,-y,-z"), (16, 16));
        assert_eq!(count("-y,x,z; x,-y,-z"), (8, 10));
        assert_eq!(count("-y,x,z; x,-y,-z; -x,-y,-z"), (27, 35));
        assert_eq!(count("-y,x,z; z,x,y"), (11, 30));
        assert_eq!(count("-y,x,z; z,x,y; -x,-y,-z"), (33, 98));
        // Of m-3m with the time free: those of O x 2 x 2.
        let half = classes("-y,x,z,1; z,x,y,1; -x,-y,-z,1; x,y,z,-1", Some(2));
        // Maps onto two elements that are not trivial: three generators beyond the derived group.
        assert_eq!(half.len(), 7);
        assert!(half.iter().all(|own| own.conjugates == 1));
    }

    #[test]
    fn cosets_make_up_the_group_and_say_what_domains_there_are() {
        let group = Operations::generated("-y,x,z,1; -x,-y,-z,1; x+1/2,y+1/2,z+1/2,1; x,y,z,-1");
        let group = group.unwrap();
        let whole = Whole::new(&group).unwrap();
        for own in whole.subgroups(None) {
            let cosets = whole.cosets(&own);
            assert_eq!(cosets.len(), own.index);
            assert_eq!(cosets[0], (0, Relation::Same));
            let mut all: Vec<usize> = (cosets.iter())
                .flat_map(|by| own.members.iter().map(|own| whole.product[by.0][*own]))
                .collect();
            all.sort_unstable();
            assert_eq!(all, (0..group.size()).collect::<Vec<_>>());
            let made: Vec<String> = whole
                .makers(&own.members)
                .iter()
                .map(|n| group.text(*n))
                .collect();
            if !made.is_empty() {
                let again = Operations::generated(&made.join("; ")).unwrap();
                assert_eq!(again.size(), own.members.len());
            }
        }
        // 4/m with the centre of the cell reversing time: one domain more, by the translation.
        let own = whole.subgroups(Some(2)).into_iter().find(|own| {
            let kinds: Vec<String> = own.members.iter().map(|n| group.text(*n)).collect();
            kinds.contains(&"x+1/2,y+1/2,z+1/2,-1".into())
                && kinds.contains(&"-y,x,z,1".into())
                && kinds.contains(&"-x,-y,-z,1".into())
        });
        assert_eq!(whole.cosets(&own.unwrap())[1].1, Relation::TimeReversal);
    }

    #[test]
    fn superspace_groups_have_subgroups_too() {
        let own = classes("-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1", None);
        assert_eq!(own.len(), 4);
        let large = Operations::generated("-y,x,z,1; z,x,y,1; -x,-y,-z,1; x+1/2,y,z; x,y,z+1/2");
        let large = large.unwrap();
        assert_eq!(large.size(), 384);
        assert!(Whole::new(&large).is_ok());
    }
}
