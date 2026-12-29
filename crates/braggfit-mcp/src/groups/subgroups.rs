//! The subgroups of a magnetic group that keep its cell, and the domains and sites in one of them.

use std::fmt::Write as _;

use braggfit_crystal::classes::{Relation, Subgroup, Whole};
use braggfit_crystal::input::{fraction, numbers};
use braggfit_crystal::{Operations as All, Vector};
use braggfit_engine::Phase;
use rmcp::schemars::{self, JsonSchema};
use serde::Deserialize;
use serde_json::{Value, json};

use super::{MagneticGroupOf, ONE, Operation, Operations, asked_for, matrix, named, site, within};

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskSubgroups {
    /// As in magnetic_group: a BNS number or symbol, operations or a Hall symbol. The group of a
    /// crystal without moments has time reversal by itself, as `Pnma1'`. Or operations of
    /// superspace, `-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1`. Left out, that of a phase of the
    /// project with time reversal by itself.
    pub group: Option<String>,
    /// The phase, if the project has several.
    pub phase: Option<String>,
    /// Other axes in those of the group, by rows. A larger cell, `2 0 0; 0 1 0; 0 0 1`, lets the
    /// subgroups lose translations of the group.
    pub axes: Option<String>,
    /// Another origin in the axes of the group.
    pub origin: Option<String>,
    /// Only subgroups with so many times fewer operations [default: 2].
    pub index: Option<usize>,
    /// Those of every index.
    #[serde(default)]
    pub all: bool,
    /// Only those of this type, 1 to 4 as in find_groups.
    pub kind: Option<u8>,
    /// Without those that have time reversal by itself, in which there are no moments.
    #[serde(default)]
    pub no_grey: bool,
    /// The number in the list of the one whose domains are asked for.
    pub pick: Option<usize>,
    /// x y z of a site to be split in the one that is picked, in the axes of the operations.
    pub point: Option<Vector>,
}

/// One of a class of conjugates.
#[derive(Clone, Debug)]
pub struct Lower {
    pub index: usize,
    pub kind: u8,
    /// Of superspace, the group of the average crystal.
    pub group: Option<&'static MagneticGroupOf>,
    /// The axes and origin of the tables in those of the operations.
    pub tables: Option<String>,
    pub conjugates: usize,
    pub generators: Vec<String>,
}

#[derive(Clone, Debug)]
pub struct Part {
    pub point: Vector,
    pub multiplicity: usize,
    pub moment: String,
}

#[derive(Clone, Debug)]
pub struct Picked {
    pub number: usize,
    /// One operation for each domain.
    pub domains: Vec<(String, Relation)>,
    pub parts: Vec<Part>,
}

#[derive(Clone, Debug)]
pub struct Subgroups {
    pub operations: usize,
    pub waves: usize,
    /// Every index that a subgroup could have.
    pub indices: Vec<usize>,
    pub list: Vec<Lower>,
    pub picked: Option<Picked>,
}

fn in_crystal(all: &All, members: &[usize]) -> Vec<Operation> {
    let turns: Vec<_> = all.turns().collect();
    let mut own: Vec<Operation> = Vec::new();
    for (rotation, shift, reverses) in members.iter().map(|own| turns[*own]) {
        let next = Operation {
            rotation,
            shift: shift.map(within),
            reverses,
        };
        if !own.iter().any(|had| had.is(&next)) {
            own.push(next);
        }
    }
    own
}

fn of_phase(phase: &Phase) -> String {
    let mut texts = vec!["x,y,z,-1".to_owned()];
    texts.extend(phase.space_group().operations().iter().map(|own| {
        let own = Operation {
            rotation: own.rotation(),
            shift: own.translation().map(|part| part.as_f64()),
            reverses: false,
        };
        own.text()
    }));
    texts.join("; ")
}

/// The operations of a group by whichever name, in the axes asked for.
fn group(asked: &AskSubgroups, phase: Option<&Phase>) -> Result<All, String> {
    let refused = |error: braggfit_crystal::CrystalError| error.to_string();
    let text = match (&asked.group, phase) {
        (Some(own), _) => own.clone(),
        (None, Some(phase)) => of_phase(phase),
        (None, None) => return Err("a group or a phase is needed".into()),
    };
    let changed = asked.axes.is_some() || asked.origin.is_some();
    if text.contains(',')
        && let Ok(own) = All::generated(&text)
        && own.waves() > 0
    {
        if changed {
            return Err("axes and origin are for groups without waves".into());
        }
        return Ok(own);
    }
    let mut own = asked_for(&text)?.0;
    if changed {
        let axes = asked.axes.as_deref().map(matrix).transpose()?;
        let origin = asked.origin.as_deref().map(numbers::<3>).transpose()?;
        let axes = axes.unwrap_or(ONE.map(|row| row.map(f64::from)));
        own = own.with(&axes, origin.unwrap_or_default())?;
    }
    let mut texts: Vec<String> = own.generators().iter().map(Operation::text).collect();
    texts.push("x,y,z,1".into());
    All::generated(&texts.join("; ")).map_err(refused)
}

/// `phase` for a question without a group.
pub fn subgroups(asked: &AskSubgroups, phase: Option<&Phase>) -> Result<Subgroups, String> {
    let all = group(asked, phase)?;
    let whole = Whole::new(&all).map_err(|error| error.to_string())?;
    let size = all.size();
    let index = (!asked.all).then(|| asked.index.unwrap_or(2));
    let fits = |own: &Subgroup| {
        let kind = all.kind(&own.members);
        asked.kind.is_none_or(|wanted| wanted == kind) && !(asked.no_grey && kind == 2)
    };
    let mut found = whole.subgroups(index);
    found.retain(fits);
    let list = found.iter().map(|own| {
        let named = named::known(&Operations::made_of(in_crystal(&all, &own.members)));
        let (group, to) = named.unzip();
        let mut makers = whole.makers(&own.members);
        if makers.is_empty() {
            makers.push(0);
        }
        Lower {
            index: own.index,
            kind: all.kind(&own.members),
            group,
            tables: to.map(|own| own.axes_text()),
            conjugates: own.conjugates,
            generators: makers.iter().map(|own| all.text(*own)).collect(),
        }
    });
    let list = list.collect();
    let picked = asked.pick.map(|number| {
        let own = number.checked_sub(1).and_then(|at| found.get(at));
        let own = own.ok_or_else(|| match found.len() {
            0 => "there is no such subgroup to pick".to_owned(),
            count => format!("pick is 1 to {count}, a number of the list"),
        })?;
        let cosets = whole.cosets(own);
        let mut parts: Vec<Part> = Vec::new();
        if let Some(point) = asked.point {
            if all.waves() > 0 {
                return Err("sites are split in groups without waves".to_owned());
            }
            let members = in_crystal(&all, &own.members);
            let every: Vec<usize> = (0..size).collect();
            let point = site(&in_crystal(&all, &every), point).point;
            let turns = in_crystal(&all, &cosets.iter().map(|own| own.0).collect::<Vec<_>>());
            let mut had: Vec<Vector> = Vec::new();
            for turn in &turns {
                let turned = super::turned(&turn.rotation, point);
                let place = std::array::from_fn(|i| within(turned[i] + turn.shift[i]));
                let close = |own: &Vector| {
                    let mut off = (0..3).map(|i| own[i] - place[i]);
                    off.all(|v: f64| (v - v.round()).abs() < super::ON_SITE)
                };
                if had.iter().any(close) {
                    continue;
                }
                let own = site(&members, place);
                had.extend(own.orbit.iter().map(|own| own.0));
                parts.push(Part {
                    point: place,
                    multiplicity: own.multiplicity,
                    moment: own.moment,
                });
            }
        }
        let domains = cosets.iter().map(|own| (all.text(own.0), own.1));
        Ok(Picked {
            number,
            domains: domains.collect(),
            parts,
        })
    });
    Ok(Subgroups {
        operations: size,
        waves: all.waves(),
        indices: (2..=size).filter(|own| size.is_multiple_of(*own)).collect(),
        list,
        picked: picked.transpose()?,
    })
}

impl Lower {
    /// `P4/mm'm', BNS 123.345`, of superspace with "average" before it.
    #[must_use]
    pub fn title(&self, waves: usize) -> String {
        let average = if waves > 0 { "average " } else { "" };
        match self.group {
            Some(own) => format!("{average}{}, BNS {}", own.symbol, own.bns),
            None => "not in the tables".into(),
        }
    }
}

impl Subgroups {
    #[must_use]
    pub fn shown(&self) -> Value {
        let list = (1..).zip(&self.list).map(|(number, own)| {
            json!({
                "number": number,
                "index": own.index,
                "kind": own.kind,
                "bns": own.group.map(|own| own.bns),
                "symbol": own.group.map(|own| own.symbol.as_str()),
                "axes_of_the_tables": own.tables,
                "conjugates": own.conjugates,
                "normal": own.conjugates == 1,
                "operations": own.generators,
            })
        });
        let picked = self.picked.as_ref().map(|own| {
            let domains = own.domains.iter();
            let domains = domains.map(|own| json!({ "operation": own.0, "relation": own.1 }));
            let sites = own.parts.iter().map(|own| {
                json!({
                    "point": own.point,
                    "multiplicity": own.multiplicity,
                    "moment": own.moment,
                })
            });
            json!({
                "number": own.number,
                "domains": domains.collect::<Vec<_>>(),
                "sites": sites.collect::<Vec<_>>(),
            })
        });
        json!({
            "operations": self.operations,
            "waves": self.waves,
            "possible_indices": self.indices,
            "subgroups": list.collect::<Vec<_>>(),
            "picked": picked,
        })
    }

    #[must_use]
    pub fn text(&self) -> String {
        let mut text = format!("{} operations in the cell\n", self.operations);
        let _ = writeln!(text, "{} classes of subgroups", self.list.len());
        for (number, own) in (1..).zip(&self.list) {
            let class = match own.conjugates {
                1 => "normal".to_owned(),
                count => format!("{count} conjugates"),
            };
            let _ = write!(
                text,
                "{number}: {}, index {}, type {}, {class}",
                own.title(self.waves),
                own.index,
                own.kind
            );
            if let Some(own) = &own.tables {
                let _ = write!(text, ", axes and origin {own}");
            }
            let _ = writeln!(text, "\n   {}", own.generators.join("; "));
        }
        if let Some(own) = &self.picked {
            text += &own.text();
        }
        text
    }
}

impl Picked {
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = format!("domains of subgroup {}\n", self.number);
        for (operation, relation) in &self.domains {
            let _ = writeln!(text, "   {operation}: {}", relation.word());
        }
        for own in &self.parts {
            let point = own.point.map(fraction).join(", ");
            let _ = writeln!(
                text,
                "site {point}: multiplicity {}, moment {}",
                own.multiplicity, own.moment
            );
        }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(group: &str) -> AskSubgroups {
        AskSubgroups {
            group: Some(group.into()),
            ..AskSubgroups::default()
        }
    }

    fn names(asked: &AskSubgroups) -> Vec<&'static str> {
        let own = subgroups(asked, None).unwrap();
        let mut names: Vec<_> = own.list.iter().map(|own| own.group.unwrap().bns).collect();
        names.sort_unstable();
        names
    }

    /// The maximal magnetic groups for a wave vector 0 in Pnma are Pnma with the primes on every
    /// choice of its mirrors: 62.441 and 62.443 to 62.449 but for the one of grey groups.
    #[test]
    fn the_magnetic_groups_of_pnma_at_the_zone_centre() {
        let asked = AskSubgroups {
            no_grey: true,
            ..of("Pnma1'")
        };
        let own = names(&asked);
        let wanted = [
            "62.441", "62.443", "62.444", "62.445", "62.446", "62.447", "62.448", "62.449",
        ];
        assert_eq!(own, wanted);
        let all = subgroups(&of("Pnma1'"), None).unwrap();
        assert_eq!(all.list.len(), 15);
        assert_eq!(all.operations, 16);
        let grey = AskSubgroups {
            kind: Some(2),
            ..of("Pnma1'")
        };
        assert_eq!(names(&grey).len(), 7);
    }

    #[test]
    fn a_site_falls_apart_with_the_group() {
        let mut asked = AskSubgroups {
            kind: Some(3),
            ..of("P4/mmm1'")
        };
        let own = subgroups(&asked, None).unwrap();
        let at = |bns: &str| {
            own.list
                .iter()
                .position(|own| own.group.unwrap().bns == bns)
        };
        // The moment along the fourfold axis leaves the four sides of the square alike.
        asked.pick = Some(at("123.345").unwrap() + 1);
        asked.point = Some([0.5, 0.0, 0.0]);
        let own = subgroups(&asked, None).unwrap().picked.unwrap();
        assert_eq!(own.domains.len(), 2);
        assert_eq!(own.domains[1], ("x,y,z,-1".into(), Relation::TimeReversal));
        assert_eq!(own.parts.len(), 1);
        assert_eq!(
            (own.parts[0].multiplicity, &*own.parts[0].moment),
            (2, "0, 0, mz")
        );
        // One across it parts them.
        let mut asked = AskSubgroups {
            index: Some(4),
            kind: Some(3),
            ..of("P4/mmm1'")
        };
        let list = subgroups(&asked, None).unwrap().list;
        let own = list
            .iter()
            .position(|own| own.group.unwrap().symbol == "Pm'm'm");
        asked.pick = Some(own.unwrap() + 1);
        asked.point = Some([0.5, 0.0, 0.0]);
        let own = subgroups(&asked, None).unwrap().picked.unwrap();
        assert_eq!(own.parts.len(), 2);
        assert!(own.parts.iter().all(|own| own.multiplicity == 1));
    }

    #[test]
    fn a_larger_cell_lets_translations_reverse_time() {
        let mut asked = of("P-11'");
        asked.axes = Some("1 0 0; 0 1 0; 0 0 2".into());
        asked.no_grey = true;
        let own = subgroups(&asked, None).unwrap();
        assert!(own.list.iter().any(|own| own.group.unwrap().bns == "2.7"));
        asked.pick = Some(own.list.len() + 1);
        assert!(subgroups(&asked, None).is_err());
    }

    #[test]
    fn groups_of_superspace_have_subgroups() {
        let own = subgroups(&of("-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1"), None).unwrap();
        assert_eq!((own.waves, own.operations, own.list.len()), (1, 4, 3));
        assert!(own.list[0].title(1).starts_with("average "));
    }
}
