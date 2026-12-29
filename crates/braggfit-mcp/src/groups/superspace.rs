//! The superspace groups that a group of the average crystal makes with waves.

use std::fmt::Write as _;

use braggfit_crystal::{Phasing, Rotation, Superspace, Vector, superspace_groups};
use braggfit_engine::Phase;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

use super::{
    ONE, Operations, asked_for, details, directions, element_of, named, rotation, tabled, within,
};
use crate::magnetic::parse_waves;

/// Parts of a turn by which a phase may go, as far as they have a letter.
const LETTERS: [(char, f64); 5] = [
    ('0', 0.0),
    ('s', 1.0 / 2.0),
    ('t', 1.0 / 3.0),
    ('q', 1.0 / 4.0),
    ('h', 1.0 / 6.0),
];

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskSuperspace {
    /// The group of the average crystal: a space group by number, symbol or operations, `62` or
    /// `P n m a`, or a magnetic one by BNS number, symbol or operations, `62.442`. Left out, the
    /// space group of a phase of the project.
    pub group: Option<String>,
    /// The phase, if the project has several.
    pub phase: Option<String>,
    /// Adds time reversal by itself to a space group: of a crystal whose moments are all in the
    /// waves.
    #[serde(default)]
    pub grey: bool,
    /// Wave vectors, one to three, `0 0 0.31; 0.2 0 0`, for the groups that have just these.
    /// [default: all kinds of waves, or with a phase its own].
    pub waves: Option<String>,
    /// All kinds of so many waves, 1 to 3 [default: 1].
    pub count: Option<usize>,
    /// The number in the list of one whose operations are wanted: one for each rotation of the
    /// average crystal, and the centring translations.
    pub pick: Option<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SuperspaceGroup {
    /// With one wave and the average group in the axes of the tables a letter for each place of
    /// its symbol: by which part of a turn the phase goes, 0, s 1/2, t 1/3, q 1/4, h 1/6.
    pub symbol: String,
    pub waves: Vec<String>,
    /// What makes the group, as set_modulated takes it.
    pub operations: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Picked {
    pub number: usize,
    /// One for each rotation of the average crystal, and the centring translations.
    pub operations: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SuperspaceGroups {
    /// The group of the average crystal.
    pub average: String,
    pub groups: Vec<SuperspaceGroup>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub picked: Option<Picked>,
}

struct Average {
    name: String,
    /// Number and symbol by places, in the axes of the tables.
    places: Option<(i32, String)>,
    all: Vec<(Rotation, Vector, bool)>,
    is_magnetic: bool,
}

/// `of` is a name or operations of a space group.
fn space(of: String, is_grey: bool) -> Result<Average, String> {
    let found = details(of, None)?;
    let mut all = Vec::new();
    for own in &found.operations {
        for step in [[0.0; 3]].iter().chain(&found.translations) {
            let shift = std::array::from_fn(|i| within(own.translation[i] + step[i]));
            if !all.contains(&(own.rotation, shift, false)) {
                all.push((own.rotation, shift, false));
            }
        }
    }
    if is_grey {
        all.extend(all.clone().into_iter().map(|own| (own.0, own.1, true)));
    }
    let symbol: String = found.symbol.split_whitespace().collect();
    let places = match found.symbol.contains(' ') {
        true => Some(found.symbol.clone()),
        false => tabled(found.number).filter(|own| own.replace(' ', "") == symbol),
    };
    let named = symbol + if is_grey { "1'" } else { "" };
    Ok(Average {
        name: match &found.setting {
            Some(axes) => format!("{named}, axes and origin {axes}"),
            None => named,
        },
        places: (places.filter(|_| found.setting.is_none())).map(|own| (found.number, own)),
        all,
        is_magnetic: is_grey,
    })
}

fn average(text: &str, is_grey: bool) -> Result<Average, String> {
    let refused = match space(text.to_owned(), is_grey) {
        Ok(own) => return Ok(own),
        Err(reason) => reason,
    };
    let (own, group) = asked_for(text).map_err(|reason| match text.contains(['.', '\'', '_']) {
        true => reason,
        false => refused,
    })?;
    if is_grey {
        return Err(
            "time reversal by itself is added to a space group, not to a magnetic one".into(),
        );
    }
    let mut all = Vec::new();
    for turn in &own.turns {
        for step in &own.lattice {
            let shift = std::array::from_fn(|i| within(turn.shift[i] + step.shift[i]));
            all.push((turn.rotation, shift, turn.reverses != step.reverses));
        }
    }
    let known = match group {
        Some(own) => Some((own, None)),
        None => named::known(&own).map(|(group, axes)| (group, Some(axes.axes_text()))),
    };
    let places = group.and_then(|own| Some((own.number, tabled(own.number)?)));
    Ok(Average {
        name: match known {
            Some((own, None)) => format!("{}, BNS {}", own.symbol, own.bns),
            Some((own, Some(axes))) => {
                format!("{}, BNS {}, axes and origin {axes}", own.symbol, own.bns)
            }
            None => "a group that is not in the tables".into(),
        },
        places,
        all,
        is_magnetic: true,
    })
}

/// The fractions in `(1/2,0,γ)`.
fn fixed(wave: &str) -> Option<Vector> {
    let mut parts =
        wave.trim_matches(['(', ')'])
            .split(',')
            .map(|own| match own.contains(['α', 'β', 'γ']) {
                true => Some(0.0),
                false => braggfit_crystal::input::numbers::<1>(own)
                    .ok()
                    .map(|own| own[0]),
            });
    Some([parts.next()??, parts.next()??, parts.next()??])
}

/// By which part of a turn an element moves the phase of a wave that it keeps.
fn letter(own: &Phasing, wave: Vector) -> Option<char> {
    if own.waves[0][0] != 1 {
        return Some('0');
    }
    let along: f64 = (0..3).map(|i| wave[i] * own.translation[i]).sum();
    let turn = within(own.shift[0] - along);
    let near = |a: f64| (a - a.round()).abs() < 1.0e-6;
    let mut all = LETTERS.iter();
    let found = all.find(|own| near(turn - own.1) || near(turn + own.1));
    found.map(|own| own.0)
}

fn letters(own: &Superspace, number: i32, places: &str) -> Option<String> {
    let [wave] = &own.waves[..] else { return None };
    let wave = fixed(wave)?;
    let all = own.phasings.iter().map(|own| super::Operation {
        rotation: own.rotation,
        shift: own.translation,
        reverses: own.reverses_time,
    });
    let all = Operations::made_of(all.collect());
    let mut text = String::new();
    let places = places.split(' ').skip(1);
    let is_monoclinic = (3..16).contains(&number);
    let places = places.filter(|own| !is_monoclinic || *own != "1");
    for (place, along) in places.zip(directions(number)) {
        for element in place.split('/') {
            let (order, improper) = element_of(element)?;
            let turned = rotation(along, order, improper, &all)?;
            let mut own = own.phasings.iter().filter(|own| own.rotation == turned);
            let first = own.next()?;
            let own = own.find(|own| !own.reverses_time).unwrap_or(first);
            text.push(letter(own, wave)?);
        }
    }
    let mut alone = own.phasings.iter();
    if let Some(own) = alone.find(|own| own.rotation == ONE && own.reverses_time) {
        text.push(letter(own, wave)?);
    }
    Some(text)
}

pub(crate) fn of_phase(phase: &Phase) -> String {
    let all =
        phase.space_group().operations().iter().map(|own| {
            super::written(&own.rotation(), own.translation().map(|part| part.as_f64()))
        });
    all.collect::<Vec<_>>().join("; ")
}

/// `Pnma(0,0,γ)0s0` as `Pnma(00g)0s0`.
fn plain(symbol: &str) -> String {
    let kept = symbol
        .chars()
        .filter(|c| !c.is_whitespace() && !matches!(c, ',' | '_'));
    let latin = kept.map(|c| match c {
        'α' => 'a',
        'β' => 'b',
        'γ' => 'g',
        other => other,
    });
    latin.collect()
}

/// The generators of the group with this symbol, if it is one of superspace.
pub fn by_symbol(text: &str) -> Result<Option<String>, String> {
    let Some((average, rest)) = text.split_once('(') else {
        return Ok(None);
    };
    let is_wave = |own: &str| own.contains(['α', 'β', 'γ', 'a', 'b', 'g']);
    if average.trim().is_empty() || !rest.split(')').next().is_some_and(is_wave) {
        return Ok(None);
    }
    let asked = AskSuperspace {
        group: Some(average.trim().to_owned()),
        count: Some(rest.matches(')').count().clamp(1, 3)),
        ..AskSuperspace::default()
    };
    let all = superspaces(&asked, None)?.groups;
    let after = |own: &str| own.split_once('(').map(|own| plain(own.1));
    let wanted = after(text);
    // Letters that are all 0 may be left out.
    let bare = |own: &SuperspaceGroup| {
        let own = after(&own.symbol)?;
        let least = own.rfind(')')? + 1;
        own[least..]
            .chars()
            .all(|c| c == '0')
            .then(|| own[..least].to_owned())
    };
    let mut found: Vec<&SuperspaceGroup> = all
        .iter()
        .filter(|own| after(&own.symbol) == wanted)
        .collect();
    if found.is_empty() {
        found.extend(all.iter().filter(|own| bare(own) == wanted));
    }
    match found[..] {
        [own] => Ok(Some(own.operations.join("; "))),
        [] => {
            let known: Vec<&str> = all.iter().map(|own| own.symbol.as_str()).collect();
            Err(format!(
                "{text} is no group of superspace known here; with this average there are {}",
                known.join(", ")
            ))
        }
        _ => Err(format!(
            "{text} may be any of {} groups: give the operations, as the list of superspace \
             groups has them",
            found.len()
        )),
    }
}

/// `phase` for a question without a group.
pub fn superspaces(
    asked: &AskSuperspace,
    phase: Option<&Phase>,
) -> Result<SuperspaceGroups, String> {
    if asked.waves.is_some() && asked.count.is_some() {
        return Err("count is for all kinds of waves, not for given ones".into());
    }
    let average = match (&asked.group, phase) {
        (Some(own), _) => average(own, asked.grey)?,
        (None, Some(phase)) => space(of_phase(phase), asked.grey)?,
        (None, None) => return Err("a group or a phase is needed".into()),
    };
    let mut waves = asked.waves.as_deref().map(parse_waves).transpose()?;
    if waves.is_none() && asked.count.is_none() && asked.group.is_none() {
        let modulated = phase.and_then(|own| own.modulated.as_ref());
        waves = modulated.map(|own| own.waves().collect());
    }
    let count = asked.count.unwrap_or(1);
    let found = superspace_groups(&average.all, average.is_magnetic, waves.as_deref(), count);
    let found = found.map_err(|error| error.to_string())?;
    let name = average.name.split(',').next().unwrap_or_default();
    let groups = found.iter().map(|own| {
        let places = average.places.as_ref();
        let tabled = places.filter(|_| waves.is_none());
        let shifts = tabled.and_then(|(number, places)| letters(own, *number, places));
        SuperspaceGroup {
            symbol: format!("{name}{}{}", own.waves.concat(), shifts.unwrap_or_default()),
            waves: own.waves.clone(),
            operations: own.generators.clone(),
        }
    });
    let groups = groups.collect::<Vec<_>>();
    let picked = asked.pick.map(|number| {
        let own = number.checked_sub(1).and_then(|at| found.get(at));
        let own = own.ok_or_else(|| match found.len() {
            0 => "there is no such group to pick".to_owned(),
            count => format!("pick is 1 to {count}, a number of the list"),
        })?;
        Ok::<_, String>(Picked {
            number,
            operations: own.operations.clone(),
        })
    });
    Ok(SuperspaceGroups {
        average: average.name,
        groups,
        picked: picked.transpose()?,
    })
}

impl SuperspaceGroups {
    #[must_use]
    pub fn text(&self) -> String {
        let mut text = match self.groups.len() {
            1 => format!("1 superspace group of {}\n", self.average),
            count => format!("{count} superspace groups of {}\n", self.average),
        };
        for (n, own) in self.groups.iter().enumerate() {
            let _ = writeln!(text, "{:>4}  {}", n + 1, own.symbol);
            let _ = writeln!(text, "      {}", own.operations.join("; "));
        }
        if let Some(own) = &self.picked {
            let _ = writeln!(
                text,
                "operations of number {} and its centring translations:",
                own.number
            );
            for own in &own.operations {
                let _ = writeln!(text, "      {own}");
            }
        }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn of(group: &str) -> AskSuperspace {
        AskSuperspace {
            group: Some(group.into()),
            ..AskSuperspace::default()
        }
    }

    fn symbols(asked: &AskSuperspace) -> Vec<String> {
        let found = superspaces(asked, None).unwrap();
        found.groups.into_iter().map(|own| own.symbol).collect()
    }

    fn sorted(mut all: Vec<String>) -> Vec<String> {
        all.sort();
        all
    }

    /// By hand: a letter that a move of the origin along the wave takes away is none.
    #[test]
    fn letters_tell_how_far_the_phase_goes() {
        assert_eq!(symbols(&of("P-1")), ["P-1(α,β,γ)0"]);
        let four = ["P4(0,0,γ)0", "P4(0,0,γ)q", "P4(0,0,γ)s"];
        let corner = ["P4(1/2,1/2,γ)0", "P4(1/2,1/2,γ)q"];
        assert_eq!(
            sorted(symbols(&of("75"))),
            sorted(
                [&four[..], &corner]
                    .concat()
                    .iter()
                    .map(|own| (*own).to_owned())
                    .collect()
            )
        );
        // 4_1 with a quarter of a turn more is 4_1 with another wave, γ + 1.
        assert_eq!(symbols(&of("P 41")), ["P41(0,0,γ)0", "P41(1/2,1/2,γ)0"]);
        assert_eq!(symbols(&of("P 6")).len(), 4);
        assert!(symbols(&of("P 6")).contains(&"P6(0,0,γ)h".to_owned()));
        assert!(symbols(&of("P 3")).contains(&"P3(0,0,γ)t".to_owned()));
        let of_pnma = sorted(symbols(&of("P n m a")));
        assert_eq!(
            of_pnma,
            [
                "Pnma(0,0,γ)000",
                "Pnma(0,0,γ)ss0",
                "Pnma(0,β,0)000",
                "Pnma(0,β,0)s0s",
                "Pnma(α,0,0)000",
                "Pnma(α,0,0)0ss"
            ]
        );
        assert_eq!(symbols(&of("P 1 21/c 1")), symbols(&of("14")));
    }

    #[test]
    fn a_symbol_stands_for_its_operations() {
        let made = |text: &str| by_symbol(text).unwrap().unwrap();
        for (number, asked) in [("62", of("62")), ("62.442", of("62.442"))] {
            for own in superspaces(&asked, None).unwrap().groups {
                let latin = own.symbol.replace('γ', "g").replace('β', "b");
                let latin = latin.replace('α', "a").replace(',', "");
                for text in [&own.symbol, &latin] {
                    assert_eq!(made(text), own.operations.join("; "), "{number} {text}");
                }
            }
        }
        assert_eq!(made("Pnma(00g)"), made("Pnma(0,0,γ)000"));
        assert_eq!(by_symbol("P 2 (0 0 1)").unwrap(), None);
        assert_eq!(by_symbol("P n m a").unwrap(), None);
        let refused = by_symbol("Pnma(0,0,γ)0s0").unwrap_err();
        assert!(refused.contains("Pnma(0,0,γ)ss0"), "{refused}");
    }

    #[test]
    fn time_reversal_has_the_last_letter() {
        let grey = AskSuperspace {
            grey: true,
            ..of("62")
        };
        let named = symbols(&of("62.442"));
        assert_eq!(sorted(symbols(&grey)), sorted(named.clone()));
        assert_eq!(named.len(), 12);
        assert_eq!(named.iter().filter(|own| own.ends_with('s')).count(), 6);
        let fourth = symbols(&of("14.80"));
        assert!(
            fourth.contains(&"P_a2_1/c(0,β,0)00s".to_owned()),
            "{fourth:?}"
        );
        let refused = superspaces(
            &AskSuperspace {
                grey: true,
                ..of("62.442")
            },
            None,
        );
        assert!(refused.unwrap_err().contains("to a space group"));
    }

    #[test]
    fn given_waves_and_several_have_no_letters() {
        let asked = AskSuperspace {
            waves: Some("0 0.31 0".into()),
            pick: Some(2),
            ..of("5")
        };
        let found = superspaces(&asked, None).unwrap();
        assert_eq!(found.groups.len(), 2);
        assert_eq!(found.groups[1].operations[0], "-x1,x2,-x3,x4+1/2");
        assert_eq!(found.picked.unwrap().operations.len(), 3);
        let two = AskSuperspace {
            count: Some(2),
            ..of("P 1")
        };
        assert_eq!(superspaces(&two, None).unwrap().groups[0].waves.len(), 2);
        let refused = |asked: AskSuperspace| superspaces(&asked, None).unwrap_err();
        let count = AskSuperspace {
            count: Some(1),
            ..asked
        };
        assert!(refused(count).contains("not for given ones"));
        let pick = AskSuperspace {
            pick: Some(0),
            ..of("62")
        };
        assert_eq!(refused(pick), "pick is 1 to 6, a number of the list");
        let star = AskSuperspace {
            waves: Some("0 0 0.31".into()),
            ..of("227")
        };
        assert!(refused(star).contains("another wave"));
        assert!(refused(of("62.999")).contains("62.999"));
        assert!(refused(of("Foo")).contains("Foo is no space group"));
    }

    #[test]
    fn operations_in_other_axes_name_the_average() {
        let found = superspaces(&of("x,y,z; -x,-y+1/2,z+1/4; x,y,z+1/2"), None).unwrap();
        assert!(
            found.average.starts_with("P21, axes and origin"),
            "{}",
            found.average
        );
        // One axis with the wave along it, across it, and with a half across it.
        assert_eq!(found.groups.len(), 3);
        assert_eq!(found.groups[0].symbol, "P21(0,0,γ)");
    }
}
