//! What the superspace group of a phase, or one that is given, lets the waves of an atom be.

use crate::crystal::{AskWaves, SiteWaves, site_waves};
use crate::engine::{Harmonic, ModulatedAtom, Phase};
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};

use crate::mcp::drawing::reciprocal;
use crate::mcp::groups::spelled_out;

#[derive(Clone, Debug, Default, PartialEq, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct AskModulatedSite {
    /// Generators of the superspace group with semicolons between them: `-x1,-x2,-x3,-x4,1;
    /// x1,x2,x3,x4+1/2,-1`. Without the last item no moments are told. Or its
    /// symbol, `Pnma(0,0,γ)ss0`. Left out, the group of a
    /// modulated phase of the project.
    pub group: Option<String>,
    /// The phase, if the project has several.
    pub phase: Option<String>,
    /// Label of one atom of the phase [default: all of them].
    pub atom: Option<String>,
    /// x y z of the average position, needed with `group`; with a phase instead of its atoms.
    pub point: Option<[f64; 3]>,
    /// Orders of the waves, `1; 2`, or with two wave vectors `1 0; 1 1` [default: 1, or
    /// those that the phase has].
    pub harmonics: Option<String>,
    /// Amplitudes to be brought to what the site allows and to the other atoms of its orbit, each
    /// as kind, number of the harmonic in the list, cosines, sines: `D 1 0.01 0 0 0 0 0; M 1 1 0
    /// 0`. D is of the position, M of the moment, O of the occupancy, B of Uiso, U of u11 u22 u33
    /// u23 u13 u12. What is missing at the end is 0 [default: those of the atom].
    pub amplitudes: Option<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct AtomWaves {
    /// Label of the atom, if it is one of a phase.
    pub atom: Option<String>,
    #[serde(flatten)]
    pub waves: SiteWaves,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ModulatedSites {
    pub sites: Vec<AtomWaves>,
}

impl ModulatedSites {
    #[must_use]
    pub fn text(&self) -> String {
        let all = self.sites.iter().map(|own| {
            let label = own.atom.as_ref().map(|own| format!("{own} at "));
            label.unwrap_or_default() + &own.waves.text()
        });
        all.collect::<Vec<_>>().join("\n")
    }
}

/// `phase` is needed if the group is not given.
pub fn modulated_sites(
    asked: &AskModulatedSite,
    phase: Option<&Phase>,
) -> Result<ModulatedSites, String> {
    if let Some(group) = &asked.group {
        if asked.atom.is_some() {
            return Err("an atom belongs to a phase: give a point with the group".into());
        }
        let point = (asked.point).ok_or("give the point whose waves are asked for")?;
        let waves = found(&AskWaves {
            group: spelled_out(group)?,
            point,
            harmonics: asked.harmonics.clone(),
            amplitudes: asked.amplitudes.clone(),
            reciprocal: None,
        })?;
        return Ok(ModulatedSites {
            sites: vec![AtomWaves { atom: None, waves }],
        });
    }
    let phase = phase.ok_or("neither a group nor a phase is given")?;
    let modulated = phase.modulated.as_ref();
    let modulated = modulated.filter(|own| !own.operations.is_empty());
    let modulated = modulated.ok_or_else(|| {
        format!(
            "{} has no operations of superspace: give the group",
            phase.name
        )
    })?;
    let waves = 1 + modulated.further_waves.len();
    // An operation without its last item leaves time as it is.
    let whole = modulated
        .operations
        .iter()
        .map(|own| match own.split(',').count() {
            items if items == 3 + waves => format!("{own},1"),
            _ => own.clone(),
        });
    let group = whole.collect::<Vec<_>>().join("; ");
    let own = |label: &str| modulated.atoms.iter().find(|own| own.site == label);
    let highest = modulated.atoms.iter().map(highest).max();
    let harmonics: Vec<Vec<i32>> = if !modulated.harmonics.is_empty() {
        modulated.harmonics.clone()
    } else if waves > 1 {
        let once = |wave: usize| (0..waves).map(|own| i32::from(own == wave)).collect();
        (0..waves).map(once).collect()
    } else {
        (1..)
            .take(highest.unwrap_or(0).max(1))
            .map(|n| vec![n])
            .collect()
    };
    let orders = harmonics.iter().map(|own| {
        let own: Vec<String> = own.iter().map(ToString::to_string).collect();
        own.join(" ")
    });
    let orders = orders.collect::<Vec<_>>().join("; ");
    let ask = |atom: Option<String>, point, amplitudes| {
        let waves = found(&AskWaves {
            group: group.clone(),
            point,
            harmonics: Some(asked.harmonics.clone().unwrap_or_else(|| orders.clone())),
            amplitudes,
            reciprocal: Some(reciprocal(phase.cell())),
        });
        let waves = waves.map_err(|error| match &atom {
            Some(label) => format!("{label}: {error}"),
            None => error,
        })?;
        Ok(AtomWaves { atom, waves })
    };
    if let Some(point) = asked.point {
        if asked.atom.is_some() {
            return Err("give an atom or a point, not both".into());
        }
        let one = ask(None, point, asked.amplitudes.clone())?;
        return Ok(ModulatedSites { sites: vec![one] });
    }
    let mut sites = phase.sites();
    if let Some(label) = &asked.atom {
        sites.retain(|own| own.label == *label);
        if sites.is_empty() {
            return Err(format!("{} has no atom {label}", phase.name));
        }
    }
    let sites = sites.into_iter().map(|site| {
        // The numbers of the harmonics are those of the phase only if they are not asked for.
        let kept = own(&site.label).filter(|_| asked.harmonics.is_none());
        let amplitudes = asked
            .amplitudes
            .clone()
            .or_else(|| kept.and_then(amplitudes));
        ask(Some(site.label), site.xyz, amplitudes)
    });
    Ok(ModulatedSites {
        sites: sites.collect::<Result<_, String>>()?,
    })
}

fn found(asked: &AskWaves) -> Result<SiteWaves, String> {
    site_waves(asked).map_err(|error| error.to_string())
}

fn highest(atom: &ModulatedAtom) -> usize {
    let moment = atom.moment.as_ref().map_or(0, |own| own.waves.len());
    (atom.occupancy.len())
        .max(atom.position.len())
        .max(atom.displacement.len())
        .max(moment)
}

/// As [`AskWaves`] takes them.
fn amplitudes(atom: &ModulatedAtom) -> Option<String> {
    let mut all: Vec<(&str, usize, Vec<f64>)> = Vec::new();
    let vectors = |all: &mut Vec<_>, kind, waves: &[Harmonic]| {
        for (number, own) in (1..).zip(waves) {
            all.push((kind, number, [own.cosine, own.sine].concat()));
        }
    };
    vectors(&mut all, "D", &atom.position);
    for (number, own) in (1..).zip(&atom.occupancy) {
        all.push(("O", number, own.to_vec()));
    }
    for (number, own) in (1..).zip(&atom.displacement) {
        let parts = own.cosine.len().max(own.sine.len());
        let full = |given: &[f64]| {
            (0..parts)
                .map(|i| given.get(i).copied().unwrap_or(0.0))
                .collect::<Vec<_>>()
        };
        let kind = if parts == 1 { "B" } else { "U" };
        if parts > 0 {
            all.push((kind, number, [full(&own.cosine), full(&own.sine)].concat()));
        }
    }
    if let Some(moment) = &atom.moment {
        vectors(&mut all, "M", &moment.waves);
    }
    all.retain(|own| own.2.iter().any(|value| *value != 0.0));
    let all = all.iter().map(|(kind, number, values)| {
        let values = values.iter().map(f64::to_string);
        format!("{kind} {number} {}", values.collect::<Vec<_>>().join(" "))
    });
    let all: Vec<String> = all.collect();
    (!all.is_empty()).then(|| all.join("; "))
}
