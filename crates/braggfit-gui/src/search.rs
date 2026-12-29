//! What is asked of a search for a structure, and what its solutions look like.

use std::collections::{BTreeMap, BTreeSet};
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::sync::Arc;

use braggfit_engine::{Body, Experiment, IntensityList, Member, Params, Phase, Quantity, State};
use braggfit_mcp::restraints;
use braggfit_mcp::search::positions;
use braggfit_mcp::valence;
use braggfit_project::search::{Beside, Candidate, SearchMoments, SearchWaves, moment_names};
use braggfit_project::{Command, Origin, Search, Snapshot, Solved, guarded};
use braggfit_search::{Around, Contact, Cost, HeldSum, Options, Overlap, Scale, Start, Weights};

use crate::cells::{parse_value, parse_whole};
use crate::model::region;

/// A known distance as it is typed.
#[derive(Clone, Debug, PartialEq)]
pub enum Near {
    Nearest {
        atom: String,
        number: String,
        to: String,
        distance: String,
        sigma: String,
    },
    Apart {
        atoms: [String; 2],
        least: String,
        sigma: String,
    },
    Angle {
        atoms: [String; 3],
        angle: String,
        sigma: String,
    },
    Torsion {
        atoms: [String; 4],
        torsion: String,
        sigma: String,
    },
    Coordination {
        atom: String,
        number: String,
        to: String,
        sigma: String,
    },
    /// The charges and the pairs as [`braggfit_mcp::valence`] reads them.
    Valences {
        charges: String,
        pairs: String,
        table: Option<PathBuf>,
        sigma: String,
        /// For the answer to its question for the table.
        alive: Arc<()>,
    },
    Repulsion {
        charges: String,
        reach: String,
        sigma: String,
    },
}

impl Near {
    pub fn nearest() -> Self {
        Self::Nearest {
            atom: String::new(),
            number: "4".into(),
            to: String::new(),
            distance: String::new(),
            sigma: "0.05".into(),
        }
    }

    pub fn apart() -> Self {
        Self::Apart {
            atoms: Default::default(),
            least: String::new(),
            sigma: "0.1".into(),
        }
    }

    pub fn angle() -> Self {
        Self::Angle {
            atoms: Default::default(),
            angle: String::new(),
            sigma: "5".into(),
        }
    }

    pub fn torsion() -> Self {
        Self::Torsion {
            atoms: Default::default(),
            torsion: String::new(),
            sigma: "10".into(),
        }
    }

    pub fn coordination() -> Self {
        Self::Coordination {
            atom: String::new(),
            number: "6".into(),
            to: String::new(),
            sigma: "0.5".into(),
        }
    }

    pub fn valences() -> Self {
        Self::Valences {
            charges: String::new(),
            pairs: String::new(),
            table: None,
            sigma: "0.2".into(),
            alive: Arc::default(),
        }
    }

    pub fn repulsion() -> Self {
        Self::Repulsion {
            charges: String::new(),
            reach: "3.2".into(),
            sigma: "1".into(),
        }
    }

    /// Its place in [`KINDS`].
    pub fn kind(&self) -> usize {
        match self {
            Self::Nearest { .. } => 0,
            Self::Apart { .. } => 1,
            Self::Angle { .. } => 2,
            Self::Torsion { .. } => 3,
            Self::Coordination { .. } => 4,
            Self::Valences { .. } => 5,
            Self::Repulsion { .. } => 6,
        }
    }

    pub fn noun(&self) -> &'static str {
        match self {
            Self::Nearest { .. } | Self::Apart { .. } => "distance",
            Self::Angle { .. } => "angle",
            Self::Torsion { .. } => "torsion",
            Self::Coordination { .. } => "coordination",
            Self::Valences { .. } => "valences",
            Self::Repulsion { .. } => "repulsion",
        }
    }

    fn from(contact: Contact) -> Self {
        match contact {
            Contact::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            } => Self::Nearest {
                atom,
                number: number.to_string(),
                to: to.join(" "),
                distance: distance.to_string(),
                sigma: sigma.to_string(),
            },
            Contact::Apart {
                atoms,
                least,
                sigma,
            } => Self::Apart {
                atoms,
                least: least.to_string(),
                sigma: sigma.to_string(),
            },
            Contact::Angle {
                atoms,
                angle,
                sigma,
            } => Self::Angle {
                atoms,
                angle: angle.to_string(),
                sigma: sigma.to_string(),
            },
            Contact::Torsion {
                atoms,
                torsion,
                sigma,
            } => Self::Torsion {
                atoms,
                torsion: torsion.to_string(),
                sigma: sigma.to_string(),
            },
            Contact::Coordination {
                atom,
                to,
                number,
                sigma,
            } => Self::Coordination {
                atom,
                number: number.to_string(),
                to: to.join(" "),
                sigma: sigma.to_string(),
            },
            Contact::Valences {
                charges,
                pairs,
                table,
                sigma,
            } => Self::Valences {
                charges: typed_charges(&charges),
                pairs: pairs.join("; "),
                table,
                sigma: sigma.to_string(),
                alive: Arc::default(),
            },
            Contact::Repulsion {
                charges,
                reach,
                sigma,
            } => Self::Repulsion {
                charges: typed_charges(&charges),
                reach: reach.to_string(),
                sigma: sigma.to_string(),
            },
        }
    }

    fn read(&self, phase: &Phase) -> Result<Contact, String> {
        let sites = phase.sites();
        let atom = |label: &str| match sites.iter().any(|site| site.label == label) {
            true => Ok(label.to_owned()),
            false if label.is_empty() => Err("choose the atoms of what is known".to_owned()),
            false => Err(format!("{} has no atom {label}", phase.name)),
        };
        let above = |text: &str, what: &str| match parse_value(text) {
            Ok(value) if value > 0.0 => Ok(value),
            _ => Err(format!("{what} “{text}” is not above 0")),
        };
        let tolerance = |text: &str| above(text, "the tolerance");
        let degrees = |text: &str, what: &str| {
            parse_value(text).map_err(|reason| format!("{what} “{text}”: {reason}"))
        };
        let near = |to: &str, from: &str| {
            let to = to.split([' ', ',']).filter(|label| !label.is_empty());
            let to = to.map(atom).collect::<Result<Vec<_>, _>>()?;
            match to.is_empty() {
                true => Err(format!("name the atoms that are near {from}")),
                false => Ok(to),
            }
        };
        match self {
            Self::Nearest {
                atom: from,
                number,
                to,
                distance,
                sigma,
            } => Ok(Contact::Nearest {
                to: near(to, from)?,
                atom: atom(from)?,
                number: parse_whole(number)?,
                distance: above(distance, "the length")?,
                sigma: tolerance(sigma)?,
            }),
            Self::Apart {
                atoms: [one, other],
                least,
                sigma,
            } => Ok(Contact::Apart {
                atoms: [atom(one)?, atom(other)?],
                least: above(least, "the length")?,
                sigma: tolerance(sigma)?,
            }),
            Self::Angle {
                atoms: [one, middle, other],
                angle,
                sigma,
            } => Ok(Contact::Angle {
                atoms: [atom(one)?, atom(middle)?, atom(other)?],
                angle: degrees(angle, "the angle")?,
                sigma: tolerance(sigma)?,
            }),
            Self::Torsion {
                atoms: [one, two, three, four],
                torsion,
                sigma,
            } => Ok(Contact::Torsion {
                atoms: [atom(one)?, atom(two)?, atom(three)?, atom(four)?],
                torsion: degrees(torsion, "the torsion")?,
                sigma: tolerance(sigma)?,
            }),
            Self::Coordination {
                atom: from,
                number,
                to,
                sigma,
            } => Ok(Contact::Coordination {
                to: near(to, from)?,
                atom: atom(from)?,
                number: above(number, "the coordination number")?,
                sigma: tolerance(sigma)?,
            }),
            Self::Valences {
                charges,
                pairs,
                table,
                sigma,
                alive: _,
            } => {
                valence::pairs(pairs)?;
                let pairs = pairs.split(';').map(str::trim);
                let pairs = pairs.filter(|pair| !pair.is_empty());
                Ok(Contact::Valences {
                    charges: valence::charges(charges)?,
                    pairs: pairs.map(str::to_owned).collect(),
                    table: table.clone(),
                    sigma: tolerance(sigma)?,
                })
            }
            Self::Repulsion {
                charges,
                reach,
                sigma,
            } => Ok(Contact::Repulsion {
                charges: valence::charges(charges)?,
                reach: above(reach, "the length")?,
                sigma: tolerance(sigma)?,
            }),
        }
    }
}

fn typed_charges(charges: &BTreeMap<String, i32>) -> String {
    let charges = charges.iter().map(|(name, own)| format!("{name}={own}"));
    charges.collect::<Vec<_>>().join(", ")
}

/// The kinds of what is known, with a weight for each.
pub const KINDS: [&str; 7] = [
    "neighbours",
    "least distances",
    "angles",
    "torsions",
    "coordination",
    "bond valences",
    "repulsion",
];

fn typed(weights: Weights) -> [String; 7] {
    let Weights {
        nearest,
        apart,
        angle,
        torsion,
        coordination,
        valences,
        repulsion,
    } = weights;
    [
        nearest,
        apart,
        angle,
        torsion,
        coordination,
        valences,
        repulsion,
    ]
    .map(|own| own.to_string())
}

fn first_temperature(options: &Options) -> String {
    let own = options.first_temperature.map(|own| own.to_string());
    own.unwrap_or_default()
}

fn around(own: Option<Around>) -> [String; 2] {
    let angle = own.map_or_else(Around::usual_angle, |own| own.angle);
    let distance = own.map(|own| own.distance.to_string());
    [distance.unwrap_or_default(), angle.to_string()]
}

/// What each run does.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Run {
    /// Anneals from values at random.
    Anywhere,
    /// Anneals from the present values.
    Present,
    /// Draws structures at random and refines the best.
    Trials,
}

impl Run {
    fn of(options: &Options) -> Self {
        match options.start {
            _ if options.trials > 0 => Self::Trials,
            Start::Anywhere => Self::Anywhere,
            Start::Present => Self::Present,
        }
    }
}

/// How many structures a run draws at random where nobody has said it.
const TRIALS: usize = 5000;

fn trials(options: &Options) -> String {
    match options.trials {
        0 => TRIALS.to_string(),
        own => own.to_string(),
    }
}

/// A sum of parameters that a search holds, as it is typed.
#[derive(Clone, Debug, Default)]
pub struct Sum {
    /// As in a restraint, "1 A/x + 2 A/y".
    pub terms: String,
    pub value: String,
    pub sigma: String,
}

impl From<HeldSum> for Sum {
    fn from(own: HeldSum) -> Self {
        let terms = own.sum.into_iter().map(|(name, factor)| (factor, name));
        Self {
            terms: Quantity::Sum(terms.collect()).to_string(),
            value: own.value.to_string(),
            sigma: own.sigma.to_string(),
        }
    }
}

impl Sum {
    fn read(&self) -> Result<HeldSum, String> {
        let wrong = || {
            let terms = &self.terms;
            format!("held sum: “{terms}” is not of the form 1 A/O1/x + -2 A/O2/x")
        };
        let number = |text: &str| parse_value(text).map_err(|reason| format!("held sum: {reason}"));
        let read = restraints::parse(&format!("sum: {} = 0 ± 1", self.terms));
        let Quantity::Sum(terms) = read.map_err(|_| wrong())?.quantity else {
            return Err(wrong());
        };
        let mut sum = BTreeMap::new();
        for (factor, name) in terms {
            *sum.entry(name).or_insert(0.0) += factor;
        }
        Ok(HeldSum {
            sum,
            value: number(&self.value)?,
            sigma: number(&self.sigma)?,
        })
    }
}

/// What the structures are compared with in one pattern, as it is typed.
#[derive(Clone, Debug)]
pub struct Target {
    /// In place of the intensities of the pattern.
    pub list: Option<PathBuf>,
    /// The points of a profile over `list`.
    pub points: Option<PathBuf>,
    pub overlap_within: String,
    pub overlap_error: String,
    /// Every intensity counts alike, whatever its esd.
    pub equal: bool,
    /// How many intensities count, from the start of the list; empty for all.
    pub first: String,
    pub cost: Option<Cost>,
    /// Every point of the pattern in place of the intensities.
    pub profile: bool,
    pub scale: Option<Scale>,
}

impl Default for Target {
    fn default() -> Self {
        Self::of(Beside::new(""))
    }
}

impl Target {
    fn of(own: Beside) -> Self {
        let overlap = own.overlap;
        Self {
            list: own.intensities,
            points: own.points,
            overlap_within: overlap.within.to_string(),
            overlap_error: overlap.error.to_string(),
            equal: overlap.equal,
            first: overlap.first.map(|own| own.to_string()).unwrap_or_default(),
            cost: own.cost,
            profile: own.profile,
            scale: own.scale,
        }
    }

    /// Whether there is a list whose reflections the points of a profile can be of, where the
    /// pattern itself is one or not.
    #[must_use]
    pub fn has_list(&self, is_list: bool, sought: Sought) -> bool {
        match sought {
            Sought::Atoms => self.list.is_some(),
            Sought::Moments | Sought::Both => is_list,
            Sought::Waves => false,
        }
    }

    /// Whether the intensities are compared one by one, and not the points of a profile.
    #[must_use]
    pub fn counts(&self, is_list: bool, sought: Sought) -> bool {
        !self.profile && !(self.points.is_some() && self.has_list(is_list, sought))
    }

    fn read(&self, pattern: &str, is_list: bool, sought: Sought) -> Result<Beside, String> {
        Ok(Beside {
            intensities: self.list.clone().filter(|_| sought == Sought::Atoms),
            points: (self.points.clone()).filter(|_| self.has_list(is_list, sought)),
            overlap: match self.profile {
                true => Overlap::default(),
                false => Overlap {
                    within: positive("overlap", &self.overlap_within)?,
                    error: positive("added error", &self.overlap_error)?,
                    equal: self.equal,
                    first: match self.first.trim() {
                        text if text.is_empty() || !self.counts(is_list, sought) => None,
                        text => NonZeroUsize::new(whole("first intensities", text, 1)?),
                    },
                },
            },
            cost: self.cost.filter(|_| !self.profile),
            profile: self.profile,
            scale: self.scale,
            ..Beside::new(pattern)
        })
    }
}

/// A pattern that is searched together with the first one.
#[derive(Clone, Debug)]
pub struct Another {
    pub pattern: String,
    pub weight: String,
    pub target: Target,
}

impl Another {
    pub fn new(pattern: &str) -> Self {
        Self::from(Beside::new(pattern))
    }
}

impl From<Beside> for Another {
    fn from(own: Beside) -> Self {
        Self {
            pattern: own.pattern.clone(),
            weight: own.weight.to_string(),
            target: Target::of(own),
        }
    }
}

/// Whether the pattern is itself a list of intensities.
pub fn is_list(experiment: &Experiment, pattern: &str) -> bool {
    let mut patterns = experiment.patterns.iter();
    let member = patterns.find(|member| member.name == pattern);
    member.is_some_and(|member| IntensityList::of(&member.setup).is_some())
}

fn whole(what: &str, text: &str, least: usize) -> Result<usize, String> {
    match parse_whole(text) {
        Ok(number) if number >= least => Ok(number),
        _ => Err(format!(
            "{what}: “{text}” is not a whole number from {least}"
        )),
    }
}

fn positive(what: &str, text: &str) -> Result<f64, String> {
    let value = parse_value(text).map_err(|reason| format!("{what}: {reason}"))?;
    match value >= 0.0 {
        true => Ok(value),
        false => Err(format!("{what}: {text} is below 0")),
    }
}

/// The search as it is typed.
#[derive(Clone, Debug)]
pub struct Form {
    pub phase: String,
    pub pattern: String,
    /// Of `pattern`.
    pub target: Target,
    pub beside: Vec<Another>,
    pub runs: String,
    pub cycles: String,
    pub seed: String,
    pub threads: String,
    pub cooling: String,
    pub temperatures: String,
    pub contact_weight: String,
    /// In the order of [`KINDS`].
    pub weights: [String; 7],
    /// Empty for the one that the search finds.
    pub first_temperature: String,
    pub run: Run,
    /// For [`Run::Trials`].
    pub trials: String,
    /// The largest first move of single parameters.
    pub steps: Vec<[String; 2]>,
    pub fixed_steps: bool,
    pub last_step: String,
    pub least_accepted: String,
    pub settling: String,
    pub sums: Vec<Sum>,
    pub same_within: String,
    /// Those of the input, in place of the rigid bodies of the model.
    pub bodies: Option<Vec<Body>>,
    /// Bodies of the model whose atoms are searched one by one.
    pub apart: BTreeSet<String>,
    /// Limits by name of a position.
    pub limits: BTreeMap<String, String>,
    /// Å and degrees around the present values for what has no limits; empty for everywhere.
    pub around: [String; 2],
    /// Those whose limits are one place.
    pub periodic: BTreeSet<String>,
    pub fixed: BTreeSet<String>,
    pub contacts: Vec<Near>,
    pub sought: Sought,
    /// μB, for a moment parameter without limits.
    pub largest: String,
    /// Whether the shares of the magnetic domains move too.
    pub shares: bool,
    /// Pairs of moment parameters of which one at a time is not 0.
    pub either: Vec<[String; 2]>,
    pub waves: Waves,
}

/// What a coefficient of a wave without limits is searched up to.
#[derive(Clone, Debug)]
pub struct Waves {
    /// Parts of the cell edge.
    pub shift: String,
    pub occupancy: String,
    /// μB.
    pub moment: String,
    /// As a part of the range of a coefficient.
    pub same_within: String,
}

impl From<&SearchWaves> for Waves {
    fn from(own: &SearchWaves) -> Self {
        Self {
            shift: own.shift.to_string(),
            occupancy: own.occupancy.to_string(),
            moment: own.moment.to_string(),
            same_within: own.same_within.to_string(),
        }
    }
}

impl Waves {
    fn read(&self, scale: Option<Scale>) -> Result<SearchWaves, String> {
        let above = |what: &str, text: &str| match positive(what, text)? {
            0.0 => Err(format!("{what}: “{text}” is not above 0")),
            value => Ok(value),
        };
        Ok(SearchWaves {
            shift: above("largest wave of positions", &self.shift)?,
            occupancy: above("largest wave of occupancies", &self.occupancy)?,
            moment: above("largest wave of moments", &self.moment)?,
            scale,
            same_within: above("one solution within", &self.same_within)?,
        })
    }
}

/// The real and the imaginary part of each coefficient among moment parameters.
pub fn parts<'a>(names: impl Iterator<Item = &'a String> + Clone) -> Vec<[String; 2]> {
    let other = |name: &String| {
        let (entry, last) = name.rsplit_once('/')?;
        let other = match last.split_once("_c") {
            Some((axis, wave)) => format!("{axis}_s{wave}"),
            None => match last.split_at_checked(1)? {
                ("m", rest) => format!("i{rest}"),
                ("c", rest) => format!("s{rest}"),
                _ => return None,
            },
        };
        let other = format!("{entry}/{other}");
        (names.clone().any(|own| *own == other)).then(|| [name.clone(), other])
    };
    names.clone().filter_map(other).collect()
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Sought {
    Atoms,
    /// While the atoms stay.
    Moments,
    /// And the extinction of a crystal, where it has a range.
    Both,
    /// Of a modulated phase, while its average structure stays.
    Waves,
}

impl Sought {
    pub fn atoms(self) -> bool {
        matches!(self, Self::Atoms | Self::Both)
    }

    pub fn moments(self) -> bool {
        matches!(self, Self::Moments | Self::Both)
    }
}

impl Default for Form {
    fn default() -> Self {
        let options = Options::default();
        Self {
            phase: String::new(),
            pattern: String::new(),
            target: Target::default(),
            beside: Vec::new(),
            runs: options.runs.to_string(),
            cycles: options.cycles.to_string(),
            seed: options.seed.to_string(),
            threads: options.threads.to_string(),
            cooling: options.cooling.to_string(),
            temperatures: options.temperatures.to_string(),
            contact_weight: options.contact_weight.to_string(),
            weights: typed(options.weights),
            first_temperature: first_temperature(&options),
            run: Run::of(&options),
            trials: trials(&options),
            steps: Vec::new(),
            fixed_steps: options.fixed_steps,
            last_step: options.last_step.to_string(),
            least_accepted: options.least_accepted.to_string(),
            settling: options.settling.to_string(),
            sums: Vec::new(),
            same_within: options.same_within.to_string(),
            bodies: None,
            apart: BTreeSet::new(),
            limits: BTreeMap::new(),
            around: around(None),
            periodic: BTreeSet::new(),
            fixed: BTreeSet::new(),
            contacts: Vec::new(),
            sought: Sought::Atoms,
            largest: SearchMoments::default().largest.to_string(),
            shares: false,
            either: Vec::new(),
            waves: Waves::from(&SearchWaves::default()),
        }
    }
}

impl Form {
    /// `search` as if it had been typed, and what it names that is not in the model.
    pub fn of(search: Search, snapshot: &Snapshot) -> (Self, Vec<String>) {
        let experiment = &snapshot.experiment;
        let options = search.options;
        let sought = match &search.moments {
            _ if search.waves.is_some() => Sought::Waves,
            None => Sought::Atoms,
            Some(own) if own.atoms => Sought::Both,
            Some(_) => Sought::Moments,
        };
        let waves = search.waves.unwrap_or_default();
        let moments = search.moments.unwrap_or_default();
        let has = |member: &&Member| {
            let mut phases = member.setup.phases.iter();
            (search.phase.as_ref()).is_none_or(|name| phases.any(|phase| phase.name == *name))
        };
        let of_phase = || experiment.patterns.iter().find(has);
        let own = |member: &Member| member.name.clone();
        let pattern = search.pattern.clone().or_else(|| of_phase().map(own));
        let mut form = Self {
            phase: search.phase.clone().unwrap_or_default(),
            pattern: pattern.unwrap_or_default(),
            target: Target::of(Beside {
                intensities: search.intensities,
                points: search.points,
                overlap: search.overlap,
                cost: search.cost,
                profile: search.profile,
                scale: waves.scale.or(moments.scale).or(search.scale),
                ..Beside::new("")
            }),
            beside: search.beside.into_iter().map(Another::from).collect(),
            runs: options.runs.to_string(),
            cycles: options.cycles.to_string(),
            seed: options.seed.to_string(),
            threads: options.threads.to_string(),
            cooling: options.cooling.to_string(),
            temperatures: options.temperatures.to_string(),
            contact_weight: options.contact_weight.to_string(),
            weights: typed(options.weights),
            first_temperature: first_temperature(&options),
            run: Run::of(&options),
            trials: trials(&options),
            steps: (options.steps.into_iter())
                .map(|(name, step)| [name, step.to_string()])
                .collect(),
            fixed_steps: options.fixed_steps,
            last_step: options.last_step.to_string(),
            least_accepted: options.least_accepted.to_string(),
            settling: options.settling.to_string(),
            sums: options.sums.into_iter().map(Sum::from).collect(),
            same_within: options.same_within.to_string(),
            bodies: search.bodies,
            apart: BTreeSet::new(),
            limits: (search.limits.into_iter())
                .map(|(name, [low, high])| (name, format!("{low} to {high}")))
                .collect(),
            around: around(search.around),
            periodic: search.periodic.into_iter().collect(),
            fixed: search.fixed.into_iter().collect(),
            contacts: search.contacts.into_iter().map(Near::from).collect(),
            sought,
            largest: moments.largest.to_string(),
            shares: moments.shares,
            either: moments.either,
            waves: Waves::from(&waves),
        };
        let together: Vec<_> = form.beside.iter().map(|own| own.pattern.clone()).collect();
        form.follow(experiment);
        let asked = [
            ("pattern", search.pattern, &form.pattern),
            ("phase", search.phase, &form.phase),
        ];
        let mut notes = Vec::new();
        for (what, asked, taken) in asked {
            if let Some(asked) = asked.filter(|asked| asked != taken) {
                notes.push(format!("[search]: no {what} is named {asked}"));
            }
        }
        for name in together {
            if !form.beside.iter().any(|own| own.pattern == name) {
                let phase = &form.phase;
                notes.push(format!(
                    "[search]: {name} is no other pattern that has the phase {phase}"
                ));
            }
        }
        match form.positions(snapshot) {
            Err(reason) => notes.push(format!("[search]: {reason}")),
            Ok(known) => notes.extend(
                (form.limits.keys().chain(&form.periodic).chain(&form.fixed))
                    .filter(|name| !known.contains_key(*name))
                    .map(|name| match form.sought {
                        Sought::Atoms => format!("[search]: {name} is not a position of the phase"),
                        Sought::Moments => format!("[search]: {name} is not a moment of the phase"),
                        Sought::Both => format!("[search]: {name} is not searched"),
                        Sought::Waves => format!("[search]: {name} is no wave of the phase"),
                    }),
            ),
        }
        (form, notes)
    }

    /// Takes the first pattern and phase in the place of what there is not.
    pub fn follow(&mut self, experiment: &Experiment) {
        let patterns = &experiment.patterns;
        let known = patterns.iter().find(|member| member.name == self.pattern);
        let Some(member) = known.or(patterns.first()) else {
            return;
        };
        self.pattern.clone_from(&member.name);
        let phases = &member.setup.phases;
        if !phases.iter().any(|phase| phase.name == self.phase) {
            let first = phases.first().map(|phase| phase.name.clone());
            self.phase = first.unwrap_or_default();
        }
        let others = self.others(experiment);
        self.beside.retain(|own| others.contains(&own.pattern));
    }

    /// The patterns that can be searched together with the one that is chosen.
    #[must_use]
    pub fn others(&self, experiment: &Experiment) -> Vec<String> {
        let has = |member: &&Member| {
            let mut phases = member.setup.phases.iter();
            member.name != self.pattern && phases.any(|phase| phase.name == self.phase)
        };
        let others = experiment.patterns.iter().filter(has);
        others.map(|member| member.name.clone()).collect()
    }

    /// Of the pattern of this name, or of the first one.
    pub fn target_of(&mut self, pattern: Option<&str>) -> Option<&mut Target> {
        let Some(pattern) = pattern else {
            return Some(&mut self.target);
        };
        let own = self.beside.iter_mut().find(|own| own.pattern == pattern);
        own.map(|own| &mut own.target)
    }

    /// The moments of the phase, in the first of the patterns searched that sees them.
    #[must_use]
    pub fn moments(&self, experiment: &Experiment) -> Vec<String> {
        let beside = self.beside.iter().map(|own| &own.pattern);
        let of = |pattern: &String| {
            let mut patterns = experiment.patterns.iter();
            let member = patterns.find(|member| member.name == *pattern)?;
            let mut phases = member.setup.phases.iter();
            let names = moment_names(phases.find(|phase| phase.name == self.phase)?);
            (!names.is_empty()).then_some(names)
        };
        let mut all = std::iter::once(&self.pattern).chain(beside);
        all.find_map(of).unwrap_or_default()
    }

    pub fn phase<'a>(&self, experiment: &'a Experiment) -> Option<&'a Phase> {
        let mut patterns = experiment.patterns.iter();
        let member = patterns.find(|member| member.name == self.pattern)?;
        let mut phases = member.setup.phases.iter();
        phases.find(|phase| phase.name == self.phase)
    }

    /// Whether the phase has magnetic domains in the pattern.
    #[must_use]
    pub fn has_domains(&self, snapshot: &Snapshot) -> bool {
        let beside = self.beside.iter().map(|own| &own.pattern);
        let patterns = std::iter::once(&self.pattern).chain(beside);
        let mut owners = patterns
            .map(|name| format!("{name}/"))
            .chain([String::new()]);
        owners.any(|owner| {
            let share = format!("{owner}{}/domain2", self.phase);
            snapshot.params.contains_key(&share)
        })
    }

    fn bodies(&self, experiment: &Experiment) -> Vec<Body> {
        if let Some(bodies) = &self.bodies {
            return bodies.clone();
        }
        let kept = |body: &&Body| body.phase != self.phase || !self.apart.contains(&body.name);
        experiment.bodies.iter().filter(kept).cloned().collect()
    }

    /// The positions or moments of the phase and what the search does with each if no range is
    /// typed.
    pub fn positions(&self, snapshot: &Snapshot) -> Result<Params, String> {
        if self.phase(&snapshot.experiment).is_none() {
            return Ok(Params::new());
        }
        let search = Search {
            phase: Some(self.phase.clone()),
            pattern: Some(self.pattern.clone()),
            beside: (self.beside.iter().filter(|_| self.sought != Sought::Waves))
                .map(|own| Beside::new(own.pattern.clone()))
                .collect(),
            bodies: self.changed_bodies(&snapshot.experiment),
            around: self.near()?,
            moments: self.asked(Vec::new())?,
            waves: self.asked_waves()?,
            ..Search::default()
        };
        guarded(|| search.variables(snapshot))
    }

    fn asked_waves(&self) -> Result<Option<SearchWaves>, String> {
        let own = (self.sought == Sought::Waves).then(|| self.waves.read(self.target.scale));
        own.transpose()
    }

    fn asked(&self, either: Vec<[String; 2]>) -> Result<Option<SearchMoments>, String> {
        if !self.sought.moments() {
            return Ok(None);
        }
        let largest = match parse_value(&self.largest) {
            Ok(value) if value > 0.0 => value,
            _ => {
                let text = &self.largest;
                return Err(format!("the largest moment “{text}” is not above 0"));
            }
        };
        Ok(Some(SearchMoments {
            atoms: self.sought.atoms(),
            shares: self.shares,
            largest,
            scale: self.target.scale,
            either,
        }))
    }

    fn changed_bodies(&self, experiment: &Experiment) -> Option<Vec<Body>> {
        if !self.sought.atoms() {
            return None;
        }
        let bodies = self.bodies(experiment);
        (bodies != experiment.bodies).then_some(bodies)
    }

    fn near(&self) -> Result<Option<Around>, String> {
        let [distance, angle] = &self.around;
        if !self.sought.atoms() || distance.trim().is_empty() {
            return Ok(None);
        }
        let above = |text: &str| match parse_value(text) {
            Ok(value) if value > 0.0 => Ok(value),
            _ => Err(format!("near the start: “{text}” is not above 0")),
        };
        Ok(Some(Around {
            distance: above(distance)?,
            angle: above(angle)?,
        }))
    }

    fn weights(&self) -> Result<Weights, String> {
        let mut read = [0.0; 7];
        for ((text, kind), own) in self.weights.iter().zip(KINDS).zip(&mut read) {
            *own = match parse_value(text) {
                Ok(value) if value >= 0.0 => value,
                _ => return Err(format!("the weight “{text}” of {kind} is not 0 or more")),
            };
        }
        let [
            nearest,
            apart,
            angle,
            torsion,
            coordination,
            valences,
            repulsion,
        ] = read;
        Ok(Weights {
            nearest,
            apart,
            angle,
            torsion,
            coordination,
            valences,
            repulsion,
        })
    }

    /// Whether a position of this state has two limits.
    pub fn limited(&self, name: &str, state: &State) -> bool {
        let own = matches!(
            state,
            State::Free {
                min: Some(_),
                max: Some(_)
            }
        );
        let typed = self
            .limits
            .get(name)
            .is_some_and(|text| !text.trim().is_empty());
        !self.fixed.contains(name) && (typed || own)
    }

    pub fn read(&self, snapshot: &Snapshot) -> Result<Search, String> {
        let experiment = &snapshot.experiment;
        let phase = self.phase(experiment).ok_or("choose a phase")?;
        let positions = self.positions(snapshot)?;
        let known = |name: &String| {
            let state = positions.get(name).map(|param| &param.state);
            state.is_some_and(|state| !matches!(state, State::Tied(_)))
        };
        let typed = self.limits.iter();
        let typed = typed.filter(|(name, text)| {
            known(name) && !self.fixed.contains(*name) && !text.trim().is_empty()
        });
        let limits = typed.map(|(name, text)| {
            let limits = region(text)
                .map_err(|_| format!("{name}: “{text}” is not a range such as 0 to 0.5"))?;
            Ok((name.clone(), limits))
        });
        let sought = self.sought;
        let target = |pattern: &str, target: &Target| {
            target.read(pattern, is_list(experiment, pattern), sought)
        };
        let beside = self.beside.iter().map(|own| {
            let of = |reason| format!("{}: {reason}", own.pattern);
            let read = target(&own.pattern, &own.target).map_err(of)?;
            let weight = positive("weight", &own.weight).map_err(of)?;
            Ok(Beside { weight, ..read })
        });
        let beside = match sought {
            Sought::Waves => Vec::new(),
            _ => beside.collect::<Result<_, String>>()?,
        };
        let first = target(&self.pattern, &self.target)?;
        Ok(Search {
            phase: Some(self.phase.clone()),
            pattern: Some(self.pattern.clone()),
            beside,
            intensities: first.intensities,
            points: first.points,
            bodies: self.changed_bodies(experiment),
            limits: limits.collect::<Result<_, String>>()?,
            around: self.near()?,
            periodic: (self.periodic.iter())
                .filter(|name| {
                    positions
                        .get(*name)
                        .is_some_and(|p| self.limited(name, &p.state))
                })
                .cloned()
                .collect(),
            fixed: self.fixed.iter().filter(|n| known(n)).cloned().collect(),
            contacts: (self.contacts.iter().filter(|_| self.sought.atoms()))
                .map(|near| near.read(phase))
                .collect::<Result<_, _>>()?,
            overlap: first.overlap,
            cost: first.cost,
            scale: first.scale.filter(|_| sought == Sought::Atoms),
            profile: first.profile,
            moments: self.asked(self.either.clone())?,
            waves: self.asked_waves()?,
            options: Options {
                seed: whole("random numbers", &self.seed, 0)? as u64,
                runs: whole("runs", &self.runs, 1)?,
                threads: whole("threads", &self.threads, 0)?,
                cycles: whole("cycles", &self.cycles, 1)?,
                cooling: positive("cooling", &self.cooling)?,
                temperatures: whole("temperatures", &self.temperatures, 1)?,
                contact_weight: positive("weight of geometry", &self.contact_weight)?,
                weights: self.weights()?,
                first_temperature: match self.first_temperature.trim() {
                    "" => None,
                    text => Some(positive("first temperature", text)?),
                },
                start: match self.run {
                    Run::Present => Start::Present,
                    Run::Anywhere | Run::Trials => Start::Anywhere,
                },
                trials: match self.run {
                    Run::Trials => whole("structures", &self.trials, 1)?,
                    Run::Anywhere | Run::Present => 0,
                },
                steps: (self.steps.iter())
                    .map(|[name, step]| {
                        let step = parse_value(step);
                        let step = step.map_err(|reason| format!("first step of {name}: {reason}"));
                        Ok((name.clone(), step?))
                    })
                    .collect::<Result<_, String>>()?,
                fixed_steps: self.fixed_steps,
                last_step: positive("last step", &self.last_step)?,
                least_accepted: positive("least taken", &self.least_accepted)?,
                settling: whole("settling cycles", &self.settling, 0)?,
                sums: self.sums.iter().map(Sum::read).collect::<Result<_, _>>()?,
                same_within: match sought {
                    Sought::Waves => Options::default().same_within,
                    _ => positive("one structure within", &self.same_within)?,
                },
            },
        })
    }
}

/// Whether the atoms or the moments of the model are as a solution has them.
pub fn holds(snapshot: &Snapshot, solved: &Solved) -> bool {
    let Some((_, positions)) = positions(&snapshot.experiment, solved) else {
        return false;
    };
    positions.iter().all(|name| {
        let now = snapshot.params.get(name).map(|now| now.value);
        now == solved.values.get(name).copied()
    })
}

/// The solution that was taken over and has not moved since.
pub fn taken<'a>(history: &'a [std::sync::Arc<Snapshot>], now: &Snapshot) -> Option<&'a Solved> {
    let solved = history.iter().rev().filter_map(|s| match &s.origin {
        Origin::Changed(Command::TakeSolution(solved)) => Some(solved),
        _ => None,
    });
    solved.into_iter().find(|solved| holds(now, solved))
}

pub type Vector = [f64; 3];

/// An atom in a drawing of the cell.
#[derive(Clone, Debug, PartialEq)]
pub struct Ball {
    pub label: String,
    /// Position in [`Drawing::elements`].
    pub element: usize,
    /// Å from the middle of the cell.
    pub at: Vector,
}

/// The atoms of a solution in one cell. A rigid body is drawn whole, even where it leaves the cell.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Drawing {
    pub elements: Vec<String>,
    pub balls: Vec<Ball>,
    pub edges: Vec<[Vector; 2]>,
    /// Å between the nearest atoms of two elements, the shortest first.
    pub shortest: Vec<(String, f64)>,
}

/// Fractions of the cell below which two images are one atom.
const COINCIDENT: f64 = 1e-3;

/// Columns are the edges of the cell in Å.
fn edges([a, b, c, alpha, beta, gamma]: [f64; 6]) -> [Vector; 3] {
    let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
    let sg = gamma.to_radians().sin();
    let y = (ca - cb * cg) / sg;
    let z = (1.0 - cb * cb - y * y).max(0.0).sqrt();
    [[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [c * cb, c * y, c * z]]
}

fn length(v: Vector) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

pub fn distance(a: Vector, b: Vector) -> f64 {
    length(std::array::from_fn(|i| a[i] - b[i]))
}

/// Every step of -1, 0 and 1 cells.
fn steps() -> impl Iterator<Item = Vector> {
    let one = [-1.0, 0.0, 1.0];
    one.into_iter()
        .flat_map(move |i| one.into_iter().flat_map(move |j| one.map(|k| [i, j, k])))
}

/// `cell` in place of that of the phase.
pub fn drawing(
    phase: &Phase,
    cell: [f64; 6],
    bodies: &[Body],
    atoms: &BTreeMap<String, Vector>,
) -> Drawing {
    let axes = edges(cell);
    let place = |xyz: Vector| -> Vector {
        std::array::from_fn(|i| (0..3).map(|k| axes[k][i] * xyz[k]).sum())
    };
    let sites = phase.sites();
    let elements: BTreeSet<String> = sites.iter().map(|site| site.element.clone()).collect();
    let elements: Vec<String> = elements.into_iter().collect();
    let element = |label: &str| {
        let site = sites.iter().find(|site| site.label == label)?;
        elements.iter().position(|own| *own == site.element)
    };
    let mut units: Vec<Vec<&String>> = Vec::new();
    for body in bodies.iter().filter(|body| body.phase == phase.name) {
        let labels = body.atoms.iter().flatten();
        units.push(labels.filter(|label| atoms.contains_key(*label)).collect());
    }
    let alone = |label: &&String| !units.iter().any(|unit| unit.contains(label));
    let alone: Vec<_> = atoms
        .keys()
        .filter(alone)
        .map(|label| vec![label])
        .collect();
    units.extend(alone);

    let mut found = Drawing::default();
    let mut nearest: BTreeMap<[usize; 2], f64> = BTreeMap::new();
    let operations: Vec<_> = (phase.space_group().operations().iter())
        .map(|operation| {
            let rotation = operation.rotation().map(|row| row.map(f64::from));
            (rotation, operation.translation().map(|t| t.as_f64()))
        })
        .collect();
    let apply = |(rotation, translation): &([Vector; 3], Vector), xyz: Vector| -> Vector {
        std::array::from_fn(|i| {
            translation[i] + (0..3).map(|k| rotation[i][k] * xyz[k]).sum::<f64>()
        })
    };
    for unit in units.iter().filter(|unit| !unit.is_empty()) {
        let first = atoms[unit[0]];
        for operation in &operations {
            let middle = apply(operation, first).map(|x| {
                let inside = x - (x + COINCIDENT).floor();
                if inside.abs() < COINCIDENT {
                    0.0
                } else {
                    inside
                }
            });
            for step in steps() {
                let origin: Vector = std::array::from_fn(|i| middle[i] + step[i]);
                if origin
                    .iter()
                    .any(|x| !(-COINCIDENT..=1.0 + COINCIDENT).contains(x))
                {
                    continue;
                }
                let start = found.balls.len();
                for label in unit {
                    // The nearest image to the first atom of the body.
                    let own = atoms[*label];
                    let own = std::array::from_fn(|i| own[i] - (own[i] - first[i]).round());
                    let turned = [apply(operation, own), apply(operation, first)];
                    let at = place(std::array::from_fn(|i| {
                        origin[i] + turned[0][i] - turned[1][i] - 0.5
                    }));
                    let Some(element) = element(label) else {
                        continue;
                    };
                    let drawn = |ball: &Ball| ball.label == **label && distance(ball.at, at) < 0.05;
                    if !found.balls[..start].iter().any(drawn) {
                        found.balls.push(Ball {
                            label: (*label).clone(),
                            element,
                            at,
                        });
                    }
                }
            }
        }
    }
    let list: Vec<(usize, Vector)> = (atoms.iter())
        .filter_map(|(label, xyz)| Some((element(label)?, *xyz)))
        .collect();
    for (index, (one, from)) in list.iter().enumerate() {
        for (other, to) in &list[index..] {
            let mut least = f64::INFINITY;
            for operation in &operations {
                let image = apply(operation, *to);
                let off: Vector = std::array::from_fn(|i| {
                    let off = image[i] - from[i];
                    off - off.round()
                });
                for step in steps() {
                    let far = length(place(std::array::from_fn(|i| off[i] + step[i])));
                    // The atom itself, also on a symmetry element.
                    if far > 0.05 {
                        least = least.min(far);
                    }
                }
            }
            let pair = [*one.min(other), *one.max(other)];
            let known = nearest.entry(pair).or_insert(f64::INFINITY);
            *known = known.min(least);
        }
    }
    let pairs = nearest.into_iter();
    found.shortest = pairs
        .map(|([a, b], far)| (format!("{}–{}", elements[a], elements[b]), far))
        .collect();
    found.shortest.sort_by(|a, b| a.1.total_cmp(&b.1));
    for axis in 0..3 {
        for corner in 0..4 {
            let mut from = [-0.5; 3];
            from[(axis + 1) % 3] += f64::from(corner & 1);
            from[(axis + 2) % 3] += f64::from(corner >> 1);
            let mut to = from;
            to[axis] += 1.0;
            found.edges.push([place(from), place(to)]);
        }
    }
    found.elements = elements;
    found
}

/// Of a solution, with the bodies it was found with.
pub fn drawing_of(snapshot: &Snapshot, one: &Candidate) -> Option<Drawing> {
    let experiment = &snapshot.experiment;
    let (phase, _) = positions(experiment, &one.solved)?;
    let mut phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    let phase = phases.find(|own| own.name == phase)?;
    let bodies = one.solved.bodies.as_ref().unwrap_or(&experiment.bodies);
    Some(drawing(phase, one.cell, bodies, &one.atoms))
}

#[cfg(test)]
mod tests {
    use std::path::Path;

    use braggfit_engine::{Modulated, ModulatedAtom, Period};

    use super::*;

    fn example() -> std::sync::Arc<Snapshot> {
        let examples = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
        let (_, project) = braggfit_cli::open(&examples.join("search.toml")).unwrap();
        project.snapshot()
    }

    fn form(snapshot: &Snapshot) -> Form {
        let mut form = Form::default();
        form.follow(&snapshot.experiment);
        form
    }

    #[test]
    fn a_form_that_nobody_touched_asks_for_the_defaults() {
        let snapshot = example();
        let form = form(&snapshot);
        let search = form.read(&snapshot).unwrap();
        let defaults = Search {
            phase: Some("sulfate".into()),
            pattern: Some("pattern".into()),
            ..Search::default()
        };
        assert_eq!(search, defaults);
        let positions = form.positions(&snapshot).unwrap();
        let free = positions
            .iter()
            .filter(|(_, param)| param.state != State::Fixed);
        let inside =
            |name: &str| name.starts_with("sulfate/so4/") && name.matches('/').count() == 3;
        assert_eq!(free.clone().count(), 9);
        assert!(free.into_iter().all(|(name, _)| !inside(name)));
    }

    #[test]
    fn what_is_typed_is_asked_for() {
        let snapshot = example();
        let mut form = form(&snapshot);
        let type_limits = |form: &mut Form, name: &str, text: &str| {
            form.limits.insert(name.into(), text.into());
        };
        type_limits(&mut form, "sulfate/Pb/x", " 0 to 0.5 ");
        type_limits(&mut form, "sulfate/Pb/y", " ");
        type_limits(&mut form, "sulfate/Pb/z", "0 to 1");
        type_limits(&mut form, "gone/Pb/z", "no range");
        form.fixed.insert("sulfate/Pb/z".into());
        form.contacts = vec![
            Near::Nearest {
                atom: "S".into(),
                number: "4".into(),
                to: "O1, O2 O3 O4".into(),
                distance: "1.48".into(),
                sigma: "0.05".into(),
            },
            Near::Apart {
                atoms: ["Pb".into(), "Pb".into()],
                least: "3.5".into(),
                sigma: "0.1".into(),
            },
        ];
        let search = form.read(&snapshot).unwrap();
        let limits = [("sulfate/Pb/x".to_owned(), [0.0, 0.5])];
        assert_eq!(search.limits, limits.into());
        assert_eq!(search.fixed.len(), 1);
        assert_eq!(search.contacts.len(), 2);
        assert_eq!(search.bodies, None);

        form.apart.insert("so4".into());
        assert_eq!(form.positions(&snapshot).unwrap().len(), 18);
        assert_eq!(form.read(&snapshot).unwrap().bodies, Some(Vec::new()));
    }

    #[test]
    fn a_search_that_fills_the_form_is_asked_for_again() {
        let snapshot = example();
        let body = snapshot.experiment.bodies[0].clone();
        let search = Search {
            waves: None,
            phase: Some("sulfate".into()),
            pattern: Some("pattern".into()),
            beside: Vec::new(),
            intensities: Some("a list.int".into()),
            points: Some("a list.spr".into()),
            bodies: Some(vec![Body {
                centre: [0.25, 0.0, 0.0],
                ..body
            }]),
            limits: [("sulfate/so4/theta".to_owned(), [0.0, 90.5])].into(),
            around: Some(Around {
                distance: 0.4,
                angle: 20.0,
            }),
            periodic: vec!["sulfate/so4/theta".into()],
            fixed: vec!["sulfate/Pb/x".into()],
            contacts: vec![
                Contact::Nearest {
                    atom: "S".into(),
                    to: vec!["O1".into(), "O2".into()],
                    number: 4,
                    distance: 1.47,
                    sigma: 0.05,
                },
                Contact::Apart {
                    atoms: ["Pb".into(), "S".into()],
                    least: 3.1,
                    sigma: 0.2,
                },
                Contact::Torsion {
                    atoms: ["O1", "S", "O2", "Pb"].map(String::from),
                    torsion: -60.0,
                    sigma: 5.0,
                },
                Contact::Angle {
                    atoms: ["O1", "S", "O2"].map(String::from),
                    angle: 109.5,
                    sigma: 3.0,
                },
                Contact::Coordination {
                    atom: "Pb".into(),
                    to: vec!["O1".into(), "O2".into()],
                    number: 7.5,
                    sigma: 0.5,
                },
                Contact::Valences {
                    charges: [("Pb".to_owned(), 2), ("O1".to_owned(), -2)].into(),
                    pairs: vec!["Pb2+ O2- 2.112 0.37".into()],
                    table: Some("a table.cif".into()),
                    sigma: 0.2,
                },
                Contact::Repulsion {
                    charges: [("Pb".to_owned(), 2), ("S".to_owned(), 6)].into(),
                    reach: 3.4,
                    sigma: 0.5,
                },
            ],
            overlap: Overlap {
                within: 0.6,
                error: 0.04,
                equal: true,
                first: None,
            },
            cost: Some(Cost::Absolute),
            scale: Some(Scale::Kept),
            profile: false,
            options: Options {
                seed: 7,
                runs: 3,
                threads: 2,
                cycles: 50,
                cooling: 0.9,
                temperatures: 60,
                contact_weight: 0.1,
                weights: Weights {
                    torsion: 2.0,
                    ..Weights::default()
                },
                first_temperature: Some(0.3),
                start: Start::Present,
                trials: 0,
                steps: [("sulfate/Pb/z".to_owned(), 0.02)].into(),
                fixed_steps: true,
                last_step: 0.002,
                least_accepted: 0.05,
                settling: 4,
                sums: vec![HeldSum {
                    sum: [
                        ("sulfate/Pb/x".to_owned(), 1.0),
                        ("sulfate/Pb/z".to_owned(), -0.5),
                    ]
                    .into(),
                    value: 0.1,
                    sigma: 0.01,
                }],
                same_within: 0.4,
            },
            moments: None,
        };
        let (form, notes) = Form::of(search.clone(), &snapshot);
        assert_eq!(form.read(&snapshot).unwrap(), search);
        assert_eq!(notes, Vec::<String>::new());
        let whole = Search {
            overlap: Overlap::default(),
            cost: None,
            profile: true,
            ..search.clone()
        };
        let (form, _) = Form::of(whole.clone(), &snapshot);
        assert_eq!(form.read(&snapshot).unwrap(), whole);
        let drawn = Search {
            points: None,
            overlap: Overlap {
                first: NonZeroUsize::new(12),
                ..Overlap::default()
            },
            options: Options {
                trials: 300,
                ..Options::default()
            },
            ..search.clone()
        };
        let (mut form, _) = Form::of(drawn.clone(), &snapshot);
        assert_eq!(form.read(&snapshot).unwrap(), drawn);
        form.sums.push(Sum {
            terms: "sulfate/Pb/x".into(),
            ..Sum::default()
        });
        let refused = form.read(&snapshot).unwrap_err();
        assert!(
            refused.starts_with("held sum: “sulfate/Pb/x” is not"),
            "{refused}"
        );

        let other = Search {
            phase: Some("sulphate".into()),
            ..search
        };
        let (_, notes) = Form::of(other, &snapshot);
        assert_eq!(notes, ["[search]: no phase is named sulphate"]);
    }

    #[test]
    fn patterns_searched_together_fill_the_form_and_are_asked_for_again() {
        let mut snapshot = Snapshot::clone(&example());
        let experiment = std::sync::Arc::make_mut(&mut snapshot.experiment);
        experiment.patterns[0].name = "first".into();
        let mut other = experiment.patterns[0].clone();
        other.name = "other".into();
        experiment.patterns.push(other);
        snapshot.params = braggfit_engine::parameters(&*snapshot.experiment).unwrap();
        let search = Search {
            phase: Some("sulfate".into()),
            pattern: Some("first".into()),
            beside: vec![Beside {
                weight: 0.4,
                intensities: Some("a list.int".into()),
                points: Some("a list.spr".into()),
                overlap: Overlap {
                    within: 0.7,
                    error: 0.02,
                    equal: true,
                    first: None,
                },
                cost: Some(Cost::Absolute),
                scale: Some(Scale::Kept),
                ..Beside::new("other")
            }],
            ..Search::default()
        };
        let (mut form, notes) = Form::of(search.clone(), &snapshot);
        assert_eq!(notes, Vec::<String>::new());
        assert_eq!(form.read(&snapshot).unwrap(), search);
        form.beside[0].target = Target {
            first: "9".into(),
            ..Target::default()
        };
        let read = form.read(&snapshot).unwrap();
        assert_eq!(read.beside[0].overlap.first, NonZeroUsize::new(9));
        assert_eq!(read.overlap.first, None);
        form.beside[0].weight = "much".into();
        let refused = form.read(&snapshot).unwrap_err();
        assert!(refused.starts_with("other: weight: "), "{refused}");

        // The pattern that becomes the first one is not searched twice.
        form.pattern = "other".into();
        form.follow(&snapshot.experiment);
        assert!(form.beside.is_empty());
        assert_eq!(form.others(&snapshot.experiment), ["first"]);
        let unknown = Search {
            beside: vec![Beside::new("third")],
            ..search
        };
        let (form, notes) = Form::of(unknown, &snapshot);
        assert!(form.beside.is_empty());
        assert!(notes[0].contains("third is no other pattern"), "{notes:?}");
    }

    #[test]
    fn a_search_for_moments_fills_the_form_and_is_asked_for_again() {
        let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/moments.toml");
        let snapshot = braggfit_cli::open(&input).unwrap().1.snapshot();
        let [x, y] = ["one/mx", "two/iy"].map(|name| format!("A/{name}"));
        let search = Search {
            phase: Some("A".into()),
            pattern: Some("pattern".into()),
            limits: [(x.clone(), [-1.5, 2.0])].into(),
            fixed: vec![y.clone()],
            profile: true,
            moments: Some(SearchMoments {
                atoms: false,
                shares: false,
                largest: 4.0,
                scale: Some(Scale::Kept),
                either: vec![["A/one/my".into(), "A/one/iy".into()]],
            }),
            ..Search::default()
        };
        let (mut form, notes) = Form::of(search.clone(), &snapshot);
        assert_eq!(notes, ["[search]: A/two/iy is not a moment of the phase"]);
        let known = form.positions(&snapshot).unwrap();
        assert!(!known.contains_key(&y) && known.contains_key(&x));
        // What was typed for the positions has no part in it.
        form.around = ["0.4".into(), "30".into()];
        form.contacts.push(Near::apart());
        form.target.list = Some("a.int".into());
        let asked = form.read(&snapshot).unwrap();
        assert_eq!(
            asked,
            Search {
                fixed: Vec::new(),
                ..search
            }
        );
        let near = form.contacts.remove(0);
        form.sought = Sought::Both;
        let asked = form.read(&snapshot).unwrap();
        assert!(asked.moments.is_some_and(|own| own.atoms));
        assert_eq!(asked.around.map(|own| own.distance), Some(0.4));
        assert_eq!(asked.intensities, None);
        let known = form.positions(&snapshot).unwrap();
        assert!(known.contains_key(&x) && known.keys().any(|name| name.ends_with("/x")));
        form.contacts.push(near);
        assert!(form.read(&snapshot).is_err());
        form.largest = "0".into();
        let refused = form.read(&snapshot).unwrap_err();
        assert!(refused.contains("the largest moment “0”"), "{refused}");
    }

    #[test]
    fn a_search_for_waves_fills_the_form_and_is_asked_for_again() {
        let mut snapshot = Snapshot::clone(&example());
        let experiment = std::sync::Arc::make_mut(&mut snapshot.experiment);
        let phase = &mut experiment.patterns[0].setup.phases[0];
        phase.modulated = Some(Modulated {
            operations: [
                "x,y,z,x4",
                "-x+1/2,-y,z+1/2,x4",
                "-x,y+1/2,-z+1/2,-x4",
                "x+1/2,-y+1/2,-z,-x4",
            ]
            .map(String::from)
            .into(),
            wave: [0.0, 0.0, 0.3],
            further_waves: Vec::new(),
            harmonics: Vec::new(),
            satellites: Vec::new(),
            period: Period::Incommensurate { order: 1 },
            atoms: vec![ModulatedAtom {
                site: "Pb".into(),
                occupancy: vec![[0.1, 0.0]],
                position: Vec::new(),
                displacement: Vec::new(),
                crenel: None,
                moment: None,
            }],
        });
        snapshot.params = braggfit_engine::parameters(&*snapshot.experiment).unwrap();
        let wave = "sulfate/Pb/occ_c1".to_owned();
        let search = Search {
            phase: Some("sulfate".into()),
            pattern: Some("pattern".into()),
            limits: [(wave.clone(), [-0.2, 0.3])].into(),
            waves: Some(SearchWaves {
                shift: 0.02,
                occupancy: 0.4,
                moment: 3.0,
                scale: Some(Scale::Kept),
                same_within: 0.05,
            }),
            ..Search::default()
        };
        let (mut form, notes) = Form::of(search.clone(), &snapshot);
        assert_eq!(notes, Vec::<String>::new());
        assert!(form.positions(&snapshot).unwrap().contains_key(&wave));
        // What was typed for the positions has no part in it.
        form.around = ["0.4".into(), "30".into()];
        form.contacts.push(Near::apart());
        form.target.list = Some("a.int".into());
        form.same_within = "0.5".into();
        assert_eq!(form.read(&snapshot).unwrap(), search);
        form.waves.occupancy = "0".into();
        let refused = form.read(&snapshot).unwrap_err();
        assert!(refused.contains("occupancies"), "{refused}");
    }

    #[test]
    fn the_two_parts_of_each_coefficient_are_paired() {
        let names = [
            "A/m/ix_2",
            "A/m/mx",
            "A/m/mx_2",
            "A/o/c1",
            "A/o/s1",
            "A/u/mz",
            "A/u/mz_c1",
            "A/u/mz_s1",
        ];
        let names = names.map(String::from);
        let found = parts(names.iter());
        let pairs = [
            ["A/m/mx_2", "A/m/ix_2"],
            ["A/o/c1", "A/o/s1"],
            ["A/u/mz_c1", "A/u/mz_s1"],
        ];
        assert_eq!(found, pairs);
    }

    #[test]
    fn what_cannot_be_read_is_named() {
        let snapshot = example();
        let refused = |change: &dyn Fn(&mut Form)| {
            let mut form = form(&snapshot);
            change(&mut form);
            form.read(&snapshot).unwrap_err()
        };
        assert!(refused(&|f| f.runs = "0".into()).starts_with("runs: “0”"));
        assert!(refused(&|f| f.cooling = "x".into()).starts_with("cooling: "));
        let limits = |f: &mut Form| {
            f.limits.insert("sulfate/Pb/x".into(), "from 0".into());
        };
        assert!(refused(&limits).contains("sulfate/Pb/x: “from 0” is not a range"));
        assert!(refused(&|f| f.contacts.push(Near::nearest())).contains("name the atoms"));
        assert!(refused(&|f| f.contacts.push(Near::apart())).contains("choose the atoms"));
        let unknown = |f: &mut Form| {
            f.contacts.push(Near::Apart {
                atoms: ["Pb".into(), "Fe".into()],
                least: "1".into(),
                sigma: "1".into(),
            });
        };
        assert_eq!(refused(&unknown), "sulfate has no atom Fe");
    }

    /// The atoms from which the pattern of the example was calculated.
    fn truth() -> BTreeMap<String, Vector> {
        [
            ("Pb", [0.7479, 0.3427, 0.2009]),
            ("S", [0.0148, 0.3741, 0.2429]),
            ("O1", [0.0310, 0.5061, 0.4024]),
            ("O2", [0.0855, 0.4138, 0.0024]),
            ("O3", [0.8151, 0.3278, 0.2261]),
            ("O4", [0.1278, 0.2487, 0.3408]),
        ]
        .map(|(label, xyz)| (label.to_owned(), xyz))
        .into()
    }

    #[test]
    fn a_body_is_drawn_whole() {
        let snapshot = example();
        let experiment = &snapshot.experiment;
        let phase = &experiment.patterns[0].setup.phases[0];
        let drawing = drawing(phase, phase.cell(), &experiment.bodies, &truth());
        assert_eq!(drawing.elements, ["O", "Pb", "S"]);
        assert_eq!(drawing.edges.len(), 12);
        let of = |label: &'static str| drawing.balls.iter().filter(move |b| b.label == label);
        let images = phase.space_group().operations().len();
        assert_eq!((of("Pb").count(), of("S").count()), (images, images));
        for sulfur in of("S") {
            let oxygen = drawing.balls.iter().filter(|ball| ball.element == 0);
            let bonds = oxygen.filter(|ball| (distance(ball.at, sulfur.at) - 1.48).abs() < 0.01);
            assert_eq!(bonds.count(), 4);
        }
        let bond = drawing.shortest.iter().find(|(pair, _)| pair == "O–S");
        assert!((bond.unwrap().1 - 1.48).abs() < 0.01);
        assert!(drawing.shortest.is_sorted_by(|a, b| a.1 <= b.1));
        assert_eq!(drawing.shortest.len(), 6);
    }

    #[test]
    fn a_solution_is_drawn_in_the_cell_it_was_found_in() {
        let snapshot = example();
        let one = Candidate {
            runs: vec![0],
            cost: 0.0,
            spread: 0.0,
            spread_in: braggfit_project::search::SpreadIn::Angstrom,
            atoms: truth(),
            moments: Vec::new(),
            cell: [5.0, 6.0, 7.0, 90.0, 90.0, 90.0],
            solved: Solved {
                values: [("sulfate/Pb/x".to_owned(), 0.7479)].into(),
                bodies: None,
                restraints: None,
            },
        };
        let drawing = drawing_of(&snapshot, &one).unwrap();
        for side in [5.0, 6.0, 7.0] {
            let same = |edge: &&[Vector; 2]| (distance(edge[0], edge[1]) - side).abs() < 1e-9;
            assert_eq!(drawing.edges.iter().filter(same).count(), 4);
        }
    }

    #[test]
    fn an_atom_on_a_corner_is_drawn_on_every_corner() {
        let snapshot = example();
        let phase = &snapshot.experiment.patterns[0].setup.phases[0];
        let one = [("Pb".to_owned(), [0.0; 3])].into();
        let drawing = drawing(phase, phase.cell(), &[], &one);
        for corner in drawing.edges.iter().flatten() {
            let there = drawing
                .balls
                .iter()
                .filter(|b| distance(b.at, *corner) < 1e-6);
            assert_eq!(there.count(), 1);
        }
    }

    #[test]
    fn a_solution_is_known_by_its_positions_alone() {
        let snapshot = example();
        let names = form(&snapshot).positions(&snapshot).unwrap().into_keys();
        let mut solved = Solved {
            values: names
                .map(|name| (name.clone(), snapshot.params[&name].value))
                .collect(),
            bodies: None,
            restraints: None,
        };
        let found = positions(&snapshot.experiment, &solved).unwrap();
        solved.values.insert("pattern/zero".into(), 7.0);
        solved.values.insert("sulfate/a".into(), 7.0);
        assert_eq!(positions(&snapshot.experiment, &solved).unwrap(), found);
        assert_eq!(found.0, "sulfate");
        assert!(holds(&snapshot, &solved));
        *solved.values.get_mut("sulfate/Pb/x").unwrap() += 0.1;
        assert!(!holds(&snapshot, &solved));
    }
}
