//! A search for the structure of a phase: how it is asked for, and what it found.

use std::collections::{BTreeMap, BTreeSet};
use std::num::NonZeroUsize;
use std::path::PathBuf;

use braggfit_engine::{Body, Experiment, Params, Phase, State};
use braggfit_project::notes::sorted;
use braggfit_project::search::{
    Beside, Candidate, Found, FoundMoment, SearchMoments, SearchWaves, SpreadIn, is_wave,
    moment_names,
};
use braggfit_project::{End, JobStatus, Snapshot, Solved, guarded};
use braggfit_search::Contact;
use rmcp::schemars::{self, JsonSchema};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::folders::Folders;
use crate::view::{Factors, bodies};

#[derive(Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Search {
    #[serde(skip_serializing)]
    pub base_revision: u64,
    /// Not needed when there is only one.
    phase: Option<String>,
    /// The pattern whose Le Bail fit gives the intensities, or one that is itself a list of a
    /// crystal and gives its own; not needed when there is only one.
    pattern: Option<String>,
    /// More patterns that the same structure is to explain.
    #[serde(default)]
    beside: Vec<Another>,
    /// A list of intensities in place of those of the pattern: a title, a Fortran format of h, k, l,
    /// value and σ, a line with the wavelength, 0 for F² or 1 for F, and 0 for a crystal or 2 for
    /// a powder, then one reflection on each line.
    intensities: Option<PathBuf>,
    /// The points of a profile as sums over the reflections of `intensities`, or for moments over
    /// those of the list that the pattern is, compared in place of its values: the .spr file that FullProf writes with that list.
    points: Option<PathBuf>,
    /// All rigid bodies of the search, as `bodies` of set_model takes them; left out, those of the
    /// project. A group of known shape is worth making one: it is six unknowns.
    bodies: Option<Vec<Value>>,
    /// Lowest and highest value by name of a position parameter, as "phase/atom/x". A distance or
    /// an angle within a body is only searched if it has limits here.
    #[serde(default)]
    limits: BTreeMap<String, [f64; 2]>,
    /// Searches near the present values what has no limits, in place of everywhere: as much on
    /// either side as this allows.
    around: Option<Around>,
    /// Names of position parameters whose two limits are one place, so that a move beyond the one
    /// goes on from the other; for the others it turns back there.
    #[serde(default)]
    periodic: Vec<String>,
    /// Names of position parameters that stay as they are.
    #[serde(default)]
    fixed: Vec<String>,
    /// What is known of distances, angles, coordinations and valences. Without any the intensities
    /// decide alone.
    #[serde(default)]
    contacts: Vec<Near>,
    /// Independent runs, 10 if left out. A structure that several of them end at is trustworthy.
    runs: Option<usize>,
    /// How often each variable is moved at one temperature, 400 if left out. More for more
    /// variables.
    cycles: Option<usize>,
    /// Of the random numbers, 1 if left out. The same one gives the same result.
    seed: Option<u64>,
    /// 0, or left out, for one on each processor.
    threads: Option<usize>,
    /// The ratio of one temperature to the one before, 0.95 if left out.
    cooling: Option<f64>,
    /// At most this many, 400 if left out.
    temperatures: Option<usize>,
    /// Of the contacts against the misfit of the data, 0.05 if left out.
    contact_weight: Option<f64>,
    /// The kinds of contacts against one another.
    weights: Option<Weights>,
    /// The temperature to start at, in units of the cost; found by trial if left out. 0 takes no
    /// move for the worse.
    first_temperature: Option<f64>,
    /// `present` starts every run at the values of the project, `anywhere`, as if left out, at
    /// random within the limits.
    start: Option<Start>,
    /// Above 0, each run draws this many structures at random within the limits, without annealing,
    /// and refines the best of them.
    trials: Option<usize>,
    /// The largest first move of a parameter, by name, in its own unit (positions in parts of the
    /// cell); for the others half the way between their limits.
    #[serde(default)]
    steps: BTreeMap<String, f64>,
    /// true keeps the steps as they are at first; otherwise they follow the share of moves taken.
    fixed_steps: Option<bool>,
    /// A run ends when all steps are this small as parts of the way between the limits, 0.01 if
    /// left out.
    last_step: Option<f64>,
    /// A run ends at a temperature where no more than this share of the moves is taken, from 0 to
    /// 1; 0 if left out, which with moving steps ends nothing.
    least_accepted: Option<f64>,
    /// The first cycles of each temperature that do not count in that share; 0 if left out.
    settling: Option<usize>,
    /// Linear sums of parameters held during the search, each as a contact is; they come with the
    /// solution as restraints.
    #[serde(default)]
    sums: Vec<HeldSum>,
    /// `squares` of the deviations over σ, or `absolute`: Σ|obs - calc| / Σ obs whatever the σ, the
    /// usual R of intensities. Left out, absolute for flipping ratios and otherwise squares. Not
    /// with `profile`.
    cost: Option<Cost>,
    /// For atoms alone; that of moments is in `moments`. `kept` compares the intensities at the
    /// scale of the project, which must then be right; `fitted`, as if left out, at the best one of
    /// each trial.
    scale: Option<Scale>,
    /// Two runs with no atom farther apart than this, 0.3 Å if left out, found one structure.
    same_within: Option<f64>,
    /// Reflections nearer to the next one than this times their mean width count as one, 0.7 if
    /// left out.
    overlap_within: Option<f64>,
    /// Added to the standard uncertainty of an intensity, relative to it, 0.03 if left out.
    overlap_error: Option<f64>,
    /// true lets every intensity count alike, whatever its standard uncertainty: for a list whose
    /// weak reflections have uncertainties too small for a model that is still rough.
    equal_weights: Option<bool>,
    /// Only this many intensities count, from the start of the list; those of a Le Bail fit are in
    /// the order of the angle.
    first: Option<NonZeroUsize>,
    /// true compares the structures with every point of the pattern, in place of the intensities
    /// of the Le Bail fit: slower, but nothing is lost where reflections overlap. Not with a list
    /// or an overlap.
    profile: Option<bool>,
    /// Searches the magnetic moments of the phase, whose atoms stay where they are unless `atoms`
    /// is true. The phase needs its `magnetic` first. `limits`, `periodic` and `fixed` are then of
    /// its moment parameters, as "phase/atom/mx", and `same_within` is in μB.
    moments: Option<Moments>,
    /// Searches the waves of a modulated phase whose average structure is known: of its positions,
    /// occupancies and moments, and its crenels. The phase needs its `modulated` with those waves
    /// first, and the pattern must have the satellites. The atoms and the wave vector stay.
    /// `limits`, `periodic` and `fixed` are then of the coefficients, as "phase/atom/x_c1". Not
    /// with `moments`, `bodies`, `around`, `contacts`, `beside`, `intensities` or `points`: no
    /// distance is calculated. The top `scale` and `same_within` are left out for those in here.
    waves: Option<Waves>,
}

#[derive(Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
struct Waves {
    /// Coefficients without limits are searched up to this on either side of 0: those of positions,
    /// in parts of the cell edge, 0.05 if left out. Those of displacement parameters stay without
    /// limits, and a crenel is searched over the whole period.
    #[serde(skip_serializing_if = "Option::is_none")]
    shift: Option<f64>,
    /// Those of occupancies, 0.5 if left out.
    #[serde(skip_serializing_if = "Option::is_none")]
    occupancy: Option<f64>,
    /// Those of moments, in μB, 10 if left out.
    #[serde(skip_serializing_if = "Option::is_none")]
    moment: Option<f64>,
    /// `fitted` for the best scale of each trial, `kept` for that of the project, which must then
    /// be right. Left out, it is fitted if some of the intensities are of main reflections.
    #[serde(skip_serializing_if = "Option::is_none")]
    scale: Option<Scale>,
    /// Two runs in which no coefficient differs by more than this part of the way between its
    /// limits, 0.1 if left out, found one structure.
    #[serde(skip_serializing_if = "Option::is_none")]
    same_within: Option<f64>,
}

#[derive(Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
struct Moments {
    /// true moves the atoms and rigid bodies together with the moments: `limits`, `periodic` and
    /// `fixed` may then name positions as well, `bodies`, `around` and `contacts` may be given,
    /// and `same_within` is in Å. The extinction of each single crystal is searched where it has
    /// `limits`, except that of Sabine; one that is tied stays at its value. Not for flipping ratios, which give the moments of atoms
    /// that stay.
    #[serde(skip_serializing_if = "Option::is_none")]
    atoms: Option<bool>,
    /// true searches the shares of the magnetic domains too, `phase/domain2`, …: none falls below
    /// 0, and with that of the first they are 1. `limits` and `fixed` may name them. Where the data
    /// leave them open the warnings say so.
    #[serde(skip_serializing_if = "Option::is_none")]
    shares: Option<bool>,
    /// Components and amplitudes without limits are searched up to this on either side of 0, in
    /// μB; 10 if left out.
    #[serde(skip_serializing_if = "Option::is_none")]
    largest: Option<f64>,
    /// `fitted` for the best scale of each trial, `kept` for that of the project, which must then
    /// be right. Left out, it is fitted if some of the intensities are of nuclei: those of moments
    /// alone do not tell the scale from the size of the moments.
    #[serde(skip_serializing_if = "Option::is_none")]
    scale: Option<Scale>,
    /// Pairs of parameters of which one at a time is not 0, as the real and the imaginary part of
    /// a coefficient that is one or the other: ["A/Mn/c1", "A/Mn/s1"].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    either: Vec<[String; 2]>,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(rename_all = "snake_case")]
enum Scale {
    Fitted,
    Kept,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(rename_all = "snake_case")]
enum Start {
    Anywhere,
    Present,
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(rename_all = "snake_case")]
enum Cost {
    Squares,
    Absolute,
}

impl From<Cost> for braggfit_search::Cost {
    fn from(cost: Cost) -> Self {
        match cost {
            Cost::Squares => Self::Squares,
            Cost::Absolute => Self::Absolute,
        }
    }
}

impl From<braggfit_search::Cost> for Cost {
    fn from(cost: braggfit_search::Cost) -> Self {
        match cost {
            braggfit_search::Cost::Squares => Self::Squares,
            braggfit_search::Cost::Absolute => Self::Absolute,
        }
    }
}

#[derive(Clone, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
struct HeldSum {
    /// The factor of each parameter by its name, as {"A/O1/x": 1, "A/O2/x": -2}. Only parameters
    /// that move by themselves.
    sum: BTreeMap<String, f64>,
    /// What factors times parameters add up to.
    value: f64,
    /// How far off it may be during the search.
    sigma: f64,
}

impl From<Scale> for braggfit_search::Scale {
    fn from(scale: Scale) -> Self {
        match scale {
            Scale::Fitted => Self::Fitted,
            Scale::Kept => Self::Kept,
        }
    }
}

impl From<braggfit_search::Scale> for Scale {
    fn from(scale: braggfit_search::Scale) -> Self {
        match scale {
            braggfit_search::Scale::Fitted => Self::Fitted,
            braggfit_search::Scale::Kept => Self::Kept,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
struct Around {
    /// In Å, of an atom or the centre of a body along each of its directions. A length within a
    /// body that the project refines has a quarter of it, an angle there 10°.
    distance: f64,
    /// In degrees, of each angle of the orientation of a body and of the torsions in it; 30 if left
    /// out.
    angle: Option<f64>,
}

#[derive(Clone, Debug, Deserialize, JsonSchema, Serialize)]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
enum Near {
    /// The `number` nearest of the atoms `to` are at `distance` (Å) from `atom`.
    Nearest {
        atom: String,
        to: Vec<String>,
        number: usize,
        distance: f64,
        /// How far off it may be during the search, in Å.
        sigma: f64,
    },
    /// The two atoms, which may be the same, are never nearer than `least` (Å).
    Apart {
        atoms: [String; 2],
        least: f64,
        /// How far off it may be during the search, in Å.
        sigma: f64,
    },
    /// The nearest images of the first and the last atom are seen at `angle` (degrees) from the
    /// second. As a restraint it stays when the solution is taken.
    Angle {
        atoms: [String; 3],
        angle: f64,
        /// How far off it may be during the search, in degrees.
        sigma: f64,
    },
    /// Along a chain of nearest images, in degrees: above 0 if the last bond is turned clockwise
    /// from the first, seen along the middle one.
    Torsion {
        atoms: [String; 4],
        torsion: f64,
        /// How far off it may be during the search, in degrees.
        sigma: f64,
    },
    /// The effective coordination number of `atom` by the atoms `to`.
    Coordination {
        atom: String,
        to: Vec<String>,
        number: f64,
        /// How far off it may be during the search.
        sigma: f64,
    },
    /// The bond valence sum of every atom is its charge.
    Valences {
        /// By label or by element; an atom with 0 takes no part. What is left out is as in the CIF.
        #[serde(default)]
        charges: BTreeMap<String, i32>,
        /// Each as "La3+ O2- 2.172 0.37": cation, anion, r0 and b in Å.
        #[serde(default)]
        pairs: Vec<String>,
        /// A CIF with parameters, for what `pairs` lacks.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        table: Option<PathBuf>,
        /// How far off a sum may be during the search, in valence units.
        sigma: f64,
    },
    /// Ions of like charge push each other: over the neighbours of an atom within `reach` the sum
    /// of q1 q2 (1/d - 1/reach) is 0.
    Repulsion {
        /// As for the valences.
        #[serde(default)]
        charges: BTreeMap<String, i32>,
        /// Up to 4.5 Å; 3.2 is usual.
        reach: f64,
        /// How far off a sum may be during the search, in e²/Å.
        sigma: f64,
    },
}

/// What a squared deviation of each kind of contact counts against one of another kind; 1 if left
/// out.
#[derive(Clone, Debug, Default, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
struct Weights {
    #[serde(skip_serializing_if = "Option::is_none")]
    nearest: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    apart: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    angle: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    torsion: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    coordination: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    valences: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    repulsion: Option<f64>,
}

impl From<Near> for Contact {
    fn from(near: Near) -> Self {
        match near {
            Near::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            } => Self::Nearest {
                atom,
                to,
                number,
                distance,
                sigma,
            },
            Near::Apart {
                atoms,
                least,
                sigma,
            } => Self::Apart {
                atoms,
                least,
                sigma,
            },
            Near::Angle {
                atoms,
                angle,
                sigma,
            } => Self::Angle {
                atoms,
                angle,
                sigma,
            },
            Near::Torsion {
                atoms,
                torsion,
                sigma,
            } => Self::Torsion {
                atoms,
                torsion,
                sigma,
            },
            Near::Coordination {
                atom,
                to,
                number,
                sigma,
            } => Self::Coordination {
                atom,
                to,
                number,
                sigma,
            },
            Near::Valences {
                charges,
                pairs,
                table,
                sigma,
            } => Self::Valences {
                charges,
                pairs,
                table,
                sigma,
            },
            Near::Repulsion {
                charges,
                reach,
                sigma,
            } => Self::Repulsion {
                charges,
                reach,
                sigma,
            },
        }
    }
}

impl From<Contact> for Near {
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
                to,
                number,
                distance,
                sigma,
            },
            Contact::Apart {
                atoms,
                least,
                sigma,
            } => Self::Apart {
                atoms,
                least,
                sigma,
            },
            Contact::Angle {
                atoms,
                angle,
                sigma,
            } => Self::Angle {
                atoms,
                angle,
                sigma,
            },
            Contact::Torsion {
                atoms,
                torsion,
                sigma,
            } => Self::Torsion {
                atoms,
                torsion,
                sigma,
            },
            Contact::Coordination {
                atom,
                to,
                number,
                sigma,
            } => Self::Coordination {
                atom,
                to,
                number,
                sigma,
            },
            Contact::Valences {
                charges,
                pairs,
                table,
                sigma,
            } => Self::Valences {
                charges,
                pairs,
                table,
                sigma,
            },
            Contact::Repulsion {
                charges,
                reach,
                sigma,
            } => Self::Repulsion {
                charges,
                reach,
                sigma,
            },
        }
    }
}

/// The arguments of the tool that ask for `search`, without `base_revision` and what is usual.
pub fn arguments(search: braggfit_project::Search) -> Value {
    let usual = braggfit_project::Search::default();
    let (options, overlap) = (search.options, search.overlap);
    let asked = Search {
        base_revision: 0,
        phase: search.phase,
        pattern: search.pattern,
        beside: search.beside.into_iter().map(Another::from).collect(),
        intensities: search.intensities,
        points: search.points,
        bodies: (search.bodies).map(|bodies| bodies.iter().map(|body| json!(body)).collect()),
        limits: search.limits,
        around: search.around.map(|around| Around {
            distance: around.distance,
            angle: Some(around.angle),
        }),
        periodic: search.periodic,
        fixed: search.fixed,
        contacts: search.contacts.into_iter().map(Near::from).collect(),
        runs: unusual(options.runs, usual.options.runs),
        cycles: unusual(options.cycles, usual.options.cycles),
        seed: unusual(options.seed, usual.options.seed),
        threads: unusual(options.threads, usual.options.threads),
        cooling: unusual(options.cooling, usual.options.cooling),
        temperatures: unusual(options.temperatures, usual.options.temperatures),
        contact_weight: unusual(options.contact_weight, usual.options.contact_weight),
        weights: (options.weights != usual.options.weights).then(|| Weights {
            nearest: unusual(options.weights.nearest, usual.options.weights.nearest),
            apart: unusual(options.weights.apart, usual.options.weights.apart),
            angle: unusual(options.weights.angle, usual.options.weights.angle),
            torsion: unusual(options.weights.torsion, usual.options.weights.torsion),
            coordination: unusual(
                options.weights.coordination,
                usual.options.weights.coordination,
            ),
            valences: unusual(options.weights.valences, usual.options.weights.valences),
            repulsion: unusual(options.weights.repulsion, usual.options.weights.repulsion),
        }),
        first_temperature: options.first_temperature,
        start: (options.start == braggfit_search::Start::Present).then_some(Start::Present),
        trials: unusual(options.trials, usual.options.trials),
        steps: options.steps,
        fixed_steps: options.fixed_steps.then_some(true),
        last_step: unusual(options.last_step, usual.options.last_step),
        least_accepted: unusual(options.least_accepted, usual.options.least_accepted),
        settling: unusual(options.settling, usual.options.settling),
        sums: (options.sums.into_iter())
            .map(|own| HeldSum {
                sum: own.sum,
                value: own.value,
                sigma: own.sigma,
            })
            .collect(),
        cost: search.cost.map(Cost::from),
        scale: search.scale.map(Scale::from),
        same_within: unusual(options.same_within, usual.options.same_within),
        overlap_within: unusual(overlap.within, usual.overlap.within),
        overlap_error: unusual(overlap.error, usual.overlap.error),
        equal_weights: overlap.equal.then_some(true),
        first: overlap.first,
        profile: search.profile.then_some(true),
        moments: search.moments.map(|own| Moments {
            atoms: own.atoms.then_some(true),
            shares: own.shares.then_some(true),
            largest: unusual(own.largest, SearchMoments::default().largest),
            scale: own.scale.map(Scale::from),
            either: own.either,
        }),
        waves: search.waves.map(|own| {
            let usual = SearchWaves::default();
            Waves {
                shift: unusual(own.shift, usual.shift),
                occupancy: unusual(own.occupancy, usual.occupancy),
                moment: unusual(own.moment, usual.moment),
                scale: own.scale.map(Scale::from),
                same_within: unusual(own.same_within, usual.same_within),
            }
        }),
    };
    let mut asked = json!(asked);
    if let Value::Object(fields) = &mut asked {
        let empty = [Value::Null, json!([]), json!({})];
        fields.retain(|name, value| {
            ["bodies", "moments", "waves"].contains(&&**name) && !value.is_null()
                || !empty.contains(value)
        });
    }
    asked
}

/// A pattern searched together with the first one.
#[derive(Debug, Deserialize, JsonSchema, Serialize)]
#[serde(deny_unknown_fields)]
struct Another {
    pattern: String,
    /// How much its misfit counts beside those of the others. 1 without it, and the first pattern
    /// has 1: the misfit of each is 1 where the structure explains nothing, so that equal weights
    /// make the patterns count alike, whatever their numbers of points.
    weight: Option<f64>,
    /// These mean for this pattern what they mean for the first one.
    intensities: Option<PathBuf>,
    points: Option<PathBuf>,
    overlap_within: Option<f64>,
    overlap_error: Option<f64>,
    equal_weights: Option<bool>,
    first: Option<NonZeroUsize>,
    profile: Option<bool>,
    cost: Option<Cost>,
    scale: Option<Scale>,
}

impl From<Beside> for Another {
    fn from(own: Beside) -> Self {
        let usual = Beside::new("");
        let overlap = own.overlap;
        Self {
            pattern: own.pattern,
            weight: unusual(own.weight, usual.weight),
            intensities: own.intensities,
            points: own.points,
            overlap_within: unusual(overlap.within, usual.overlap.within),
            overlap_error: unusual(overlap.error, usual.overlap.error),
            equal_weights: overlap.equal.then_some(true),
            first: overlap.first,
            profile: own.profile.then_some(true),
            cost: own.cost.map(Cost::from),
            scale: own.scale.map(Scale::from),
        }
    }
}

impl Another {
    fn of(self, folders: &Folders) -> Result<Beside, String> {
        let mut own = Beside::new(self.pattern);
        put(&mut own.weight, self.weight);
        own.intensities = (self.intensities.map(|path| folders.input(&path))).transpose()?;
        own.points = (self.points.map(|path| folders.input(&path))).transpose()?;
        put(&mut own.overlap.within, self.overlap_within);
        put(&mut own.overlap.error, self.overlap_error);
        put(&mut own.overlap.equal, self.equal_weights);
        own.overlap.first = self.first;
        put(&mut own.profile, self.profile);
        own.cost = self.cost.map(Into::into);
        own.scale = self.scale.map(Into::into);
        Ok(own)
    }
}

fn unusual<T: PartialEq>(value: T, usual: T) -> Option<T> {
    (value != usual).then_some(value)
}

fn put<T>(place: &mut T, asked: Option<T>) {
    if let Some(value) = asked {
        *place = value;
    }
}

impl Search {
    pub fn of(
        self,
        snapshot: &Snapshot,
        folders: &Folders,
    ) -> Result<braggfit_project::Search, String> {
        let mut search = braggfit_project::Search {
            phase: self.phase,
            pattern: self.pattern,
            beside: (self.beside.into_iter())
                .map(|own| own.of(folders))
                .collect::<Result<_, _>>()?,
            intensities: (self.intensities.map(|path| folders.input(&path))).transpose()?,
            points: (self.points.map(|path| folders.input(&path))).transpose()?,
            bodies: (self.bodies.map(|asked| bodies(snapshot, asked))).transpose()?,
            limits: self.limits,
            around: self.around.map(|around| braggfit_search::Around {
                distance: around.distance,
                angle: around
                    .angle
                    .unwrap_or_else(braggfit_search::Around::usual_angle),
            }),
            periodic: self.periodic,
            fixed: self.fixed,
            contacts: (self.contacts.into_iter())
                .map(|near| {
                    let mut own = Contact::from(near);
                    if let Contact::Valences {
                        table: Some(table), ..
                    } = &mut own
                    {
                        *table = folders.input(table)?;
                    }
                    Ok(own)
                })
                .collect::<Result<_, String>>()?,
            cost: self.cost.map(Into::into),
            scale: self.scale.map(Into::into),
            ..braggfit_project::Search::default()
        };
        let options = &mut search.options;
        put(&mut options.runs, self.runs);
        put(&mut options.cycles, self.cycles);
        put(&mut options.seed, self.seed);
        put(&mut options.threads, self.threads);
        put(&mut options.cooling, self.cooling);
        put(&mut options.temperatures, self.temperatures);
        put(&mut options.contact_weight, self.contact_weight);
        let weights = self.weights.unwrap_or_default();
        put(&mut options.weights.nearest, weights.nearest);
        put(&mut options.weights.apart, weights.apart);
        put(&mut options.weights.angle, weights.angle);
        put(&mut options.weights.torsion, weights.torsion);
        put(&mut options.weights.coordination, weights.coordination);
        put(&mut options.weights.valences, weights.valences);
        put(&mut options.weights.repulsion, weights.repulsion);
        options.first_temperature = self.first_temperature;
        if let Some(Start::Present) = self.start {
            options.start = braggfit_search::Start::Present;
        }
        put(&mut options.trials, self.trials);
        options.steps = self.steps;
        put(&mut options.fixed_steps, self.fixed_steps);
        put(&mut options.last_step, self.last_step);
        put(&mut options.least_accepted, self.least_accepted);
        put(&mut options.settling, self.settling);
        let sums = self.sums.into_iter().map(|own| braggfit_search::HeldSum {
            sum: own.sum,
            value: own.value,
            sigma: own.sigma,
        });
        options.sums = sums.collect();
        put(&mut options.same_within, self.same_within);
        put(&mut search.overlap.within, self.overlap_within);
        put(&mut search.overlap.error, self.overlap_error);
        put(&mut search.overlap.equal, self.equal_weights);
        search.overlap.first = self.first;
        put(&mut search.profile, self.profile);
        search.moments = self.moments.map(|own| SearchMoments {
            atoms: own.atoms.unwrap_or_default(),
            shares: own.shares.unwrap_or_default(),
            largest: own.largest.unwrap_or(SearchMoments::default().largest),
            scale: own.scale.map(Into::into),
            either: own.either,
        });
        search.waves = self.waves.map(|own| {
            let mut waves = SearchWaves::default();
            put(&mut waves.shift, own.shift);
            put(&mut waves.occupancy, own.occupancy);
            put(&mut waves.moment, own.moment);
            put(&mut waves.same_within, own.same_within);
            waves.scale = own.scale.map(Into::into);
            waves
        });
        Ok(search)
    }
}

/// What speaks against the best solution that the search of `status` found, and then what it rests
/// on where nothing is wrong.
pub fn doubts(status: &JobStatus, found: &Found) -> (Vec<String>, Vec<String>) {
    let (mut doubts, notes) = sorted(&found.warnings, &status.snapshot.experiment);
    if (found.candidates.first()).is_some_and(|best| best.runs.len() < 2) {
        doubts.push(
            "a single run ended at the best solution, which may be a wrong one: search again with \
             more runs or cycles"
                .into(),
        );
    }
    (doubts, notes)
}

/// Adds what a search did so far, and what it found, to the `value` of its job.
pub fn progress(status: &JobStatus, value: &mut Value) {
    value["runs_done"] = json!(status.runs.len());
    value["run_count"] = json!(status.run_count);
    let Some(End::Search { found, .. }) = &status.end else {
        let costs = status.runs.iter().map(|run| run.cost);
        value["lowest_cost"] = json!(costs.reduce(f64::min));
        return;
    };
    let (problems, notes) = doubts(status, found);
    let problems = problems.iter().map(|text| json!({ "text": text }));
    value["problems"] = problems.collect();
    if !notes.is_empty() {
        value["notes"] = json!(notes);
    }
    if let [own] = &found.patterns[..] {
        value["le_bail"] = json!(own.factors.map(Factors::from));
    } else {
        let explained = found.patterns.iter().map(|own| {
            json!({
                "pattern": own.pattern,
                "weight": own.weight,
                "intensities": own.observed,
                "le_bail": own.factors.map(Factors::from),
            })
        });
        value["patterns"] = explained.collect();
    }
    value["intensities"] = json!(found.observed());
    let solution = |(index, one): (usize, &Candidate)| {
        let mut shown = json!({
            "solution": index + 1,
            "runs": one.runs.len(),
            "cost": one.cost,
        });
        let misfits: BTreeMap<_, _> = found.misfits(one).collect();
        if !misfits.is_empty() {
            shown["cost_by_pattern"] = json!(misfits);
        }
        let spread = match one.spread_in {
            SpreadIn::Angstrom => "spread_angstrom",
            SpreadIn::Magneton => "spread_bohr_magnetons",
            SpreadIn::Range => "spread_of_the_range",
        };
        shown[spread] = json!(one.spread);
        if !one.atoms.is_empty() {
            shown["atoms"] = json!(one.atoms);
        }
        if !one.moments.is_empty() {
            let moment = |own: &FoundMoment| {
                let values: BTreeMap<_, _> = own.values.iter().cloned().collect();
                json!({
                    "name": own.name,
                    "largest_bohr_magnetons": own.largest,
                    "values": values,
                })
            };
            let what = match one.spread_in {
                SpreadIn::Range => "waves",
                _ => "moments",
            };
            shown[what] = one.moments.iter().map(moment).collect();
        }
        shown
    };
    let solutions = found.candidates.iter().enumerate().map(solution);
    value["solutions"] = solutions.collect();
}

/// The solution of this number, from 1, that the search of a job found.
pub fn solution(status: &JobStatus, number: usize) -> Result<Solved, String> {
    let id = status.id;
    let found = match &status.end {
        None => return Err(format!("job {id} is still running: see job_status")),
        Some(End::Search { found, .. }) => found,
        Some(End::Failed(reason)) => return Err(format!("job {id} failed: {reason}")),
        Some(_) => return Err(format!("job {id} is no search")),
    };
    let one = number
        .checked_sub(1)
        .and_then(|index| found.candidates.get(index));
    one.map(|one| one.solved.clone()).ok_or_else(|| {
        let count = found.candidates.len();
        format!("job {id} has no solution {number}: it found {count}")
    })
}

/// The positions of a phase that a search can move, with what it does to each.
pub fn positions_of(phase: &Phase, bodies: &[Body]) -> Result<Params, String> {
    guarded(|| braggfit_search::positions(phase, bodies).map_err(|error| error.to_string()))
}

/// The phase a solution is of, and its positions, moments, waves and extinction: besides them it has the
/// cell and the zero of the Le Bail fit.
pub fn positions(experiment: &Experiment, solved: &Solved) -> Option<(String, Vec<String>)> {
    let bodies = solved.bodies.as_ref().unwrap_or(&experiment.bodies);
    let phases = (experiment.patterns.iter()).flat_map(|member| &member.setup.phases);
    phases.into_iter().find_map(|phase| {
        let own = positions_of(phase, bodies).ok()?;
        let own = own
            .into_keys()
            .chain(moment_names(phase))
            .filter(|name| solved.values.contains_key(name));
        let extinction = format!("{}/extinction", phase.name);
        let inner = format!("/{extinction}");
        let weakens = |name: &&String| name.starts_with(&extinction) || name.contains(&inner);
        let of_phase = format!("{}/", phase.name);
        let waves = |name: &&String| {
            phase.modulated.is_some() && name.starts_with(&of_phase) && is_wave(name)
        };
        let others = (solved.values.keys()).filter(|name| weakens(name) || waves(name));
        let own: BTreeSet<String> = own.chain(others.cloned()).collect();
        let own: Vec<_> = own.into_iter().collect();
        (!own.is_empty()).then(|| (phase.name.clone(), own))
    })
}

/// The positions or moments of a solution that no refinement moves until they are freed.
pub fn still_fixed(snapshot: &Snapshot, solved: &Solved) -> Vec<String> {
    let Some((_, mut positions)) = positions(&snapshot.experiment, solved) else {
        return Vec::new();
    };
    positions.retain(|name| {
        (snapshot.params.get(name)).is_some_and(|param| param.state == State::Fixed)
    });
    positions
}

#[cfg(test)]
mod tests {
    use braggfit_search::{Cost, HeldSum, Options, Overlap, Scale, Start};

    use super::*;

    #[test]
    fn the_arguments_ask_for_the_same_search_again() {
        let input = concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples/search.toml");
        let snapshot = braggfit_cli::open(std::path::Path::new(input))
            .unwrap()
            .1
            .snapshot();
        let folders = Folders::new(&std::env::temp_dir(), None).unwrap();
        let annealed = Options {
            first_temperature: Some(0.0),
            start: Start::Present,
            steps: [("A/Pb/x".to_owned(), 0.02)].into(),
            sums: vec![HeldSum {
                sum: [("A/O1/x".to_owned(), 1.0), ("A/O2/x".to_owned(), -2.0)].into(),
                value: 0.1,
                sigma: 0.01,
            }],
            fixed_steps: true,
            last_step: 0.002,
            least_accepted: 0.05,
            settling: 4,
            ..Options::default()
        };
        let drawn = Options {
            trials: 300,
            ..Options::default()
        };
        for options in [annealed, drawn] {
            let search = braggfit_project::Search {
                options,
                overlap: Overlap {
                    first: NonZeroUsize::new(12),
                    ..Overlap::default()
                },
                cost: Some(Cost::Absolute),
                scale: Some(Scale::Kept),
                moments: Some(SearchMoments {
                    shares: true,
                    ..SearchMoments::default()
                }),
                ..braggfit_project::Search::default()
            };
            let mut asked = arguments(search.clone());
            asked["base_revision"] = json!(0);
            let read: Search = serde_json::from_value(asked).unwrap();
            assert_eq!(read.of(&snapshot, &folders).unwrap(), search);
        }
        let search = braggfit_project::Search {
            waves: Some(SearchWaves {
                shift: 0.02,
                occupancy: 0.3,
                moment: 4.0,
                scale: Some(Scale::Kept),
                same_within: 0.05,
            }),
            ..braggfit_project::Search::default()
        };
        let mut asked = arguments(search.clone());
        asked["base_revision"] = json!(0);
        let read: Search = serde_json::from_value(asked).unwrap();
        assert_eq!(read.of(&snapshot, &folders).unwrap(), search);
        let usual = arguments(braggfit_project::Search::default());
        assert_eq!(usual, json!({}));
    }
}
