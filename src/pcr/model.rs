//! What a control file says, for powder patterns with constant wavelengths or by time of flight.
//!
//! The numbers of patterns, phases, atoms and so on are the lengths of the lists. Fields bear
//! the names of the FullProf manual.

use std::collections::BTreeMap;

use crate::pcr::text::{At, Issue, Number};

/// A value and its codeword: 10 times the number of the refined parameter plus a multiplier,
/// all with the sign of the multiplier; zero is fixed.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Coded {
    pub value: Number,
    pub code: Number,
}

impl Coded {
    /// Number of the refined parameter; 0 is no parameter.
    #[must_use]
    pub fn parameter(&self) -> u32 {
        // Saturates; no program has that many parameters.
        (self.code.get().abs() / 10.0) as u32
    }

    /// By how much the value moves with the refined parameter.
    #[must_use]
    pub fn multiplier(&self) -> f64 {
        let code = self.code.get();
        let multiplier = code.abs() - 10.0 * f64::from(self.parameter());
        // The subtraction leaves digits the file does not have.
        code.signum() * (1.0e6 * multiplier).round() / 1.0e6
    }

    #[must_use]
    pub fn is_refined(&self) -> bool {
        self.code.get() != 0.0
    }
}

pub type Param = At<Coded>;

macro_rules! record {
    ($(#[$doc:meta])* $name:ident: $type:ty { $($field:ident $label:literal,)* }) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, Default, PartialEq)]
        pub struct $name {
            $(pub $field: $type,)*
        }

        impl $name {
            pub const LABELS: &'static [&'static str] = &[$($label),*];

            #[must_use]
            pub fn get(&self, label: &str) -> Option<$type> {
                match label {
                    $($label => Some(self.$field),)*
                    _ => None,
                }
            }

            /// The labels `find` knows nothing of keep their default.
            pub(crate) fn find(find: impl Fn(&str) -> Option<$type>) -> Self {
                Self {
                    $($field: find($label).unwrap_or_default(),)*
                }
            }

            #[must_use]
            pub fn values(&self) -> Vec<$type> {
                vec![$(self.$field),*]
            }
        }
    };
}

record! {
    /// Line 4, what holds for all patterns.
    Control: i32 {
        dum "Dum", ias "Ias", cry "Cry", opt "Opt", aut "Aut",
    }
}
record! {
    /// Line 4 of one pattern.
    PatternControl: i32 {
        job "Job", npr "Npr", nor "Nor", iwg "Iwg", ilo "Ilo", res "Res", ste "Ste", uni "Uni",
        cor "Cor", anm "Anm", int "Int",
    }
}
record! {
    /// Line 7, what holds for all patterns.
    Output: i32 {
        mat "Mat", pcr "Pcr", nli "NLI", rpa "Rpa", sym "Sym", sho "Sho",
    }
}
record! {
    /// Line 7 of one pattern.
    PatternOutput: i32 {
        ipr "Ipr", ppl "Ppl", ioc "Ioc", ls1 "Ls1", ls2 "Ls2", ls3 "Ls3", prf "Prf", ins "Ins",
        hkl "Hkl", fou "Fou", ana "Ana",
    }
}
record! {
    /// Line 8.
    Optics: Number {
        lambda1 "Lambda1", lambda2 "Lambda2", ratio "Ratio", bkpos "Bkpos", wdt "Wdt",
        cthm "Cthm", mu_r "muR", asy_lim "AsyLim", rpolarz "Rpolarz", second_mu_r "2nd-muR",
    }
}
record! {
    /// Line 9, what holds for all patterns.
    Cycles: Number {
        ncy "NCY", eps "Eps", r_at "R_at", r_an "R_an", r_pr "R_pr", r_gl "R_gl",
    }
}
record! {
    /// Line 9 of one pattern.
    Range: Number {
        min "Thmin", step "Step", max "Thmax", psd "PSD", sent0 "Sent0",
    }
}
record! {
    /// Line 14.
    Shifts: Param {
        zero "Zero", sycos "SyCos", sysin "SySin", lambda "Lambda",
    }
}
record! {
    /// Line 14 of a pattern by energy: E = Zero + StE1/d + StE2/d² (keV).
    EnergyLaw: Param {
        zero "Zero", ste1 "StE1", ste2 "StE2",
    }
}
record! {
    /// Line 14 of a pattern by time of flight: t = Zero + Dtt1 d + Dtt2 d² + Dtt_1overd/d (µs).
    FlightLaw: Param {
        zero "Zero", dtt1 "Dtt1", dtt2 "Dtt2", dtt_1overd "Dtt_1overd",
    }
}
record! {
    /// Line 16, the calibration of the thermal neutrons with `Npr` = 10.
    ThermalLaw: Param {
        zero "Zerot", dtt1 "Dtt1t", dtt2 "Dtt2t", x_cross "x-cross", width "Width",
    }
}
record! {
    /// Line 15.
    Microabsorption: Param {
        p0 "P0", cp "Cp", tau "Tau",
    }
}
record! {
    /// Line 19, what holds for all patterns.
    PhaseControl: i32 {
        dis "Dis", ang "Ang", jbt "Jbt", isy "Isy", str "Str", nvk "Nvk",
    }
}
record! {
    /// Line 19-1, what holds for all patterns.
    PhaseExtra: i32 {
        jvi "Jvi", jdi "Jdi", hel "Hel", sol "Sol", mom "Mom", ter "Ter", domains "N_Domains",
    }
}
record! {
    /// Lines 19 to 19-1 of one pattern, the integers.
    ContributionControl: i32 {
        irf "Irf", npr "Npr", jtyp "Jtyp", nsp_ref "Nsp_Ref", ph_shift "Ph_Shift",
    }
}
record! {
    /// Lines 19 to 19-1 of one pattern, the real numbers.
    Orientation: Number {
        pr1 "Pr1", pr2 "Pr2", pr3 "Pr3", brind "Brind", rmu_a "RMua", rmu_b "RMub",
        rmu_c "RMuc",
    }
}
record! {
    /// Line 26.
    Sample: Param {
        scale "Scale", shape1 "Shape1", bov "Bov", str1 "Str1", str2 "Str2", str3 "Str3",
    }
}
record! {
    /// Line 27.
    Widths: Param {
        u "U", v "V", w "W", x "X", y "Y", gau_siz "GauSiz", lor_siz "LorSiz",
    }
}
record! {
    /// Line 29.
    Cell: Param {
        a "a", b "b", c "c", alpha "alpha", beta "beta", gamma "gamma",
    }
}
record! {
    /// Line 30.
    Shape: Param {
        pref1 "Pref1", pref2 "Pref2", asy1 "Asy1", asy2 "Asy2", asy3 "Asy3", asy4 "Asy4",
        s_l "S_L", d_l "D_L",
    }
}
record! {
    /// What lines 26 to 33 have for time of flight alone.
    FlightProfile: Param {
        extinc "Extinc",
        sigma2 "Sigma-2", sigma1 "Sigma-1", sigma0 "Sigma-0", sigma_q "Sigma-Q",
        g_strain "Iso-GStrain", g_size "Iso-GSize", l_size "Ani-LSize",
        gamma2 "Gamma-2", gamma1 "Gamma-1", gamma0 "Gamma-0", l_str "LStr", l_siz "LSiz",
        alph0 "alph0", beta0 "beta0", alph1 "alph1", beta1 "beta1", alph_q "alphQ",
        beta_q "betaQ",
        abs1 "ABS1", abs2 "ABS2",
        alph0t "alph0t", beta0t "beta0t", alph1t "alph1t", beta1t "beta1t",
    }
}
record! {
    /// The extinction of integrated intensities.
    ListExtinction: Param {
        ext1 "Ext1", ext2 "Ext2", ext3 "Ext3", ext4 "Ext4", ext5 "Ext5", ext6 "Ext6", ext7 "Ext7",
    }
}
record! {
    /// Line 25 of an atom.
    Site: Param {
        x "X", y "Y", z "Z", biso "Biso", occ "Occ",
    }
}
record! {
    /// Lines 25 of the first atom of a rigid body.
    Placement: Param {
        option "P6", theta "THETA", phi "PHI", x "X0", y "Y0", z "Z0", chi "CHI", satellite "P16",
    }
}
record! {
    /// The dimensionless β of an atom with N_t = 2.
    Beta: Param {
        b11 "B11", b22 "B22", b33 "B33", b12 "B12", b13 "B13", b23 "B23",
    }
}

/// Which of the two arrangements of the same items the file has.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Layout {
    /// One pattern, whose items stand on the lines of the common ones.
    Single,
    /// `NPATT` patterns with lines of their own.
    Multi,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pcr {
    /// The first line; it begins with COMM in the single layout.
    pub title: At<String>,
    pub layout: Layout,
    pub control: At<Control>,
    pub output: At<Output>,
    /// `VARY` and `FIX` lines.
    pub commands: Vec<At<String>>,
    pub cycles: At<Cycles>,
    /// Number of refined parameters.
    pub refined: At<i32>,
    pub patterns: Vec<Pattern>,
    pub phases: Vec<Phase>,
    pub limits: Vec<At<Limit>>,
    /// The settings of a search, there when `Cry` is 2 or 3.
    pub search: Vec<At<Vec<Number>>>,
    pub sums: Vec<At<RestrainedSum>>,
    /// Those of simulated annealing, where `Cry` is 3; it has no restrained sums.
    pub constraints: Vec<At<Constraint>>,
    /// The parts of the patterns to plot.
    pub plots: Vec<At<Vec<Number>>>,
    /// The first value in the file with each number of a parameter, whatever it is of.
    pub numbered: BTreeMap<u32, Param>,
}

/// A linear restraint: Σ factor × value of a numbered parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct RestrainedSum {
    pub name: String,
    pub target: Number,
    pub sigma: Number,
    pub when: Option<Temperature>,
    /// A factor and the number of a parameter.
    pub terms: Vec<(Number, i32)>,
}

/// The value of a numbered parameter as Σ factor × value of another.
#[derive(Clone, Debug, PartialEq)]
pub struct Constraint {
    pub name: String,
    pub number: i32,
    /// A factor and the number of a parameter.
    pub terms: Vec<(Number, i32)>,
}

/// The temperatures of the sample at which something holds.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Temperature {
    Above(Number),
    Below(Number),
}

impl Temperature {
    /// `T>x` or `T<x`, without a gap.
    #[must_use]
    pub fn parse(word: &str) -> Option<Self> {
        let limit = |text: &str| text.parse().ok().and_then(Number::new);
        match word.strip_prefix("T>") {
            Some(text) => limit(text).map(Self::Above),
            None => word.strip_prefix("T<").and_then(limit).map(Self::Below),
        }
    }

    /// Whether it holds at `now`, in K.
    #[must_use]
    pub fn holds(self, now: f64) -> bool {
        match self {
            Self::Above(limit) => now > limit.get(),
            Self::Below(limit) => now < limit.get(),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pattern {
    /// Whether the pattern takes part, and its weight; the single layout has neither.
    pub active: At<bool>,
    pub weight: Option<At<Number>>,
    pub control: At<PatternControl>,
    /// Name of the data file; only the multi layout has it.
    pub data: Option<At<String>>,
    /// Name of the resolution file, there when `Res` is not zero.
    pub resolution: Option<At<String>>,
    pub output: At<PatternOutput>,
    /// Name of a file with points of the profile, there when `Ipr` is −2; for −1 it is that of the
    /// control file.
    pub points: Option<At<String>>,
    /// With time of flight and with energies there are only `Bkpos` and `Wdt`.
    pub optics: At<Optics>,
    /// `Ratio` again, with the codeword that only a line of commands gives it.
    pub ratio: Param,
    /// There when `Uni` is 1; `shifts` are then zero.
    pub flight: Option<Flight>,
    /// There when `Uni` is 2; `shifts` are then zero.
    pub energy: Option<Energy>,
    /// All zero when the file leaves it to the data.
    pub range: At<Range>,
    /// Empty in a list.
    pub background: Background,
    pub excluded: Vec<At<[Number; 2]>>,
    pub scattering: Vec<At<Scattering>>,
    pub shifts: Shifts,
    pub microabsorption: Option<Microabsorption>,
    /// `Iscale Idif`, there when `Ppl` is 1.
    pub plot: Option<At<Vec<i32>>>,
    /// Whether integrated intensities take the place of the pattern. `optics`, `shifts` and, with
    /// several patterns, `range` are then zero.
    pub is_list: bool,
    /// The `WGHT` line after `Iwg` = 3.
    pub weights: Option<At<String>>,
}

/// A detector at a fixed angle in a white beam of X-rays.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Energy {
    pub iabscor: At<i32>,
    pub law: EnergyLaw,
    /// Scattering angle (degrees), or twice its half's sine if it is not above 2.
    pub two_theta: At<Number>,
}

/// A detector bank at a pulsed neutron source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flight {
    pub iabscor: At<i32>,
    pub law: FlightLaw,
    /// There with `Npr` = 10, where the other law is that of the epithermal neutrons.
    pub thermal: Option<ThermalLaw>,
    /// Scattering angle (degrees).
    pub two_theta: At<Number>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Background {
    /// In powers of 2θ/Bkpos − 1: 6 coefficients; with `Nba` = −3 the powers up to 8, 1/T, 1/T²
    /// and 1/T³.
    Polynomial(Vec<Param>),
    /// `Nba` = −4: Σ cₖ cos(k·2θ), 18 coefficients; with time of flight cos(k·πt/t_last).
    Cosine(Vec<Param>),
    /// `Nba` = −5, 24 coefficients; T₁ runs from −1 at the first point to 1 at the last.
    Chebyshev(Vec<Param>),
    /// `Nba` = −1: Σ amplitude·sin(Qr)/(Qr) in addition to the polynomial.
    Debye {
        polynomial: Vec<Param>,
        amplitudes: Vec<Param>,
        distances: Vec<Param>,
    },
    /// `Nba` = 1: a file, changed by four coefficients.
    File(Vec<Param>),
    /// `Nba` = −2: a file, changed by Fourier filtering.
    Filter(At<Vec<i32>>),
    /// `Nba` above 1: straight lines between points.
    Linear(Vec<Point>),
    /// `Nba` below −5.
    Spline(Vec<Point>),
}

impl Background {
    /// Line the background begins on.
    #[must_use]
    pub fn line(&self) -> usize {
        match self {
            Self::Polynomial(values)
            | Self::Cosine(values)
            | Self::Chebyshev(values)
            | Self::File(values)
            | Self::Debye {
                polynomial: values, ..
            } => values.first().map_or(0, |v| v.line),
            Self::Filter(window) => window.line,
            Self::Linear(points) | Self::Spline(points) => {
                points.first().map_or(0, |p| p.value.line)
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub two_theta: Number,
    pub value: Param,
}

/// Line 12, an entry of the scattering factors.
#[derive(Clone, Debug, PartialEq)]
pub struct Scattering {
    pub name: String,
    /// f′, or the scattering length of neutrons.
    pub dfp: Number,
    pub dfpp: Number,
    pub ity: i32,
    pub form: Form,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Form {
    /// From the program's tables.
    Tabulated,
    /// Coefficients of Gaussians and a constant.
    Gaussians(At<Vec<Number>>),
    /// f by 2000 sinθ/λ, where the manual has sinθ/λ.
    Table(Vec<At<[Number; 2]>>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Phase {
    pub name: At<String>,
    /// The lines from `COMMANDS` to `END_COMMANDS`, without these two.
    pub commands: Vec<At<String>>,
    pub control: At<PhaseControl>,
    pub atz: Number,
    pub extra: Option<At<PhaseExtra>>,
    /// One per pattern; `None` where the phase does not contribute.
    pub contributions: Vec<Option<Contribution>>,
    /// `DIS_MAX ANG_MAX BVS` and what follows it.
    pub bonds: Vec<At<String>>,
    pub space_group: At<String>,
    pub symmetry: Option<Symmetry>,
    pub group: Option<MagneticGroup>,
    /// Of a magnetic phase without operators of its own: 1 or −1 for each operator of the space
    /// group, −1 with time reversal.
    pub time_reversal: Option<At<String>>,
    pub superspace: Option<Superspace>,
    pub atoms: Vec<Atom>,
    /// There when `Jbt` is 6 or −6.
    pub modes: Option<Modes>,
    /// `NAMEPAR VALUE CODE`, `Furth` lines of a phase of rigid bodies.
    pub user: Vec<(String, Param)>,
    /// Line 44: propagation vectors.
    pub waves: Vec<[Param; 3]>,
    /// Restraints of distances and angles.
    pub restraints: Vec<At<String>>,
    /// Restraints of the sizes of moments.
    pub sizes: Vec<At<String>>,
}

/// Lines 23 to 24: the user's own operators.
#[derive(Clone, Debug, PartialEq)]
pub struct Symmetry {
    /// `Nsym Cen Laue`; Nsym is the number of operators.
    pub header: At<[i32; 3]>,
    pub operators: Vec<At<String>>,
    /// Of a magnetic phase.
    pub moments: Option<MomentSymmetry>,
}

/// A magnetic space group, Isy 2 with Jbt 10 or -10. The manual says nothing of it; this is after
/// the program's list of changes and the files that it writes.
#[derive(Clone, Debug, PartialEq)]
pub struct MagneticGroup {
    /// `Transform to standard: …` and `Parent Space Group: …`, which the program uses only where
    /// the operators are missing.
    pub settings: Vec<At<String>>,
    /// `Cen`: 2 with the inversion at the origin in addition to the operators; none where only the
    /// symbol gives the group.
    pub cen: Option<At<i32>>,
    pub centring: Vec<At<[Number; 3]>>,
    /// The anti-centring vectors, translations with time reversal.
    pub reversing: Vec<At<[Number; 3]>>,
    /// Such as `2 -x,y+1/2,-z,-1`, with -1 for time reversal.
    pub operators: Vec<At<String>>,
}

/// The manual says nothing of symmetry modes; this is after files and what the program does.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Modes {
    /// `V_MODES` and `A_MODES`.
    pub displacive: Amplitudes,
    /// `M_MODES` and `MA_MODES`.
    pub magnetic: Amplitudes,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Amplitudes {
    pub modes: Vec<At<Mode>>,
    /// Name and value; a mode has the place of its amplitude, counted from 1, as its number.
    pub values: Vec<(String, Param)>,
    /// `Max_Amplitude`.
    pub limit: Option<At<Number>>,
}

/// What a mode does to one atom.
#[derive(Clone, Debug, PartialEq)]
pub struct Mode {
    pub number: i32,
    pub atom: String,
    pub representation: String,
    pub vector: [Number; 3],
    pub factor: Number,
}

/// What a phase of Jbt 7 or -7 has besides those of the other kinds. The manual says nothing of it;
/// this is after the files that the program writes.
#[derive(Clone, Debug, PartialEq)]
pub struct Superspace {
    /// Such as `-x,-y,z+1/2,t+1/2,1`: t is the coordinate of the wave, the last item 1 or, with
    /// time reversal, -1.
    pub generators: Vec<At<String>>,
    /// `NUC_MOD`: the letters of the waves that the program reads of atoms, out of `DOBUC`; those of
    /// the positions, `D`, without the line.
    pub kinds: At<String>,
    /// `Q_coeff`: how often each wave vector is in the harmonics that the amplitudes of the atoms
    /// belong to.
    pub harmonics: Vec<At<Vec<i32>>>,
    /// `nharm`, by wave vector.
    pub orders: Vec<At<i32>>,
    /// `sintl_lim`, by wave vector. The largest of them is the largest sinθ/λ of every satellite.
    pub limits: Vec<At<Number>>,
}

/// What the operators do with the moments, by lines for each operator.
#[derive(Clone, Debug, PartialEq)]
pub enum MomentSymmetry {
    /// Matrices, `MagMat` for each operator; none after an operator that starts with `SHUB`, which
    /// has the matrix on its own line.
    Matrices {
        count: i32,
        lines: Vec<Vec<At<String>>>,
    },
    /// Basis functions: the real parts and, with `Ireps` below zero, the imaginary ones.
    Basis {
        ireps: i32,
        /// One for each function: 0 where its coefficient is real, 1 where it is imaginary.
        imaginary: At<Vec<i32>>,
        lines: Vec<Vec<At<String>>>,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    pub label: String,
    pub kind: String,
    pub site: Site,
    /// `In Fin Spc`; the N_t between them is 2 with a `beta` and 0 without.
    pub numbers: At<[i32; 3]>,
    pub beta: Option<Beta>,
    /// Of an object in the place of an atom.
    pub object: Option<Object>,
    /// Of an atom whose moment along the field has a shape of its own.
    pub density: Option<Density>,
    /// Of an atom in a rigid body.
    pub rigid: Option<Rigid>,
    /// Of an atom in a magnetic phase.
    pub moment: Option<Moment>,
    /// Of an atom in superspace whose `Max_Qcoeff` is negative.
    pub modulation: Option<Modulation>,
}

/// The waves of an atom, harmonic after harmonic, each with its cosines before its sines.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Modulation {
    /// `Dcos-Dsin`: x, y and z.
    pub positions: Vec<Param>,
    /// `Ocos-Osin`.
    pub occupancies: Vec<Param>,
    /// `Bcos-Bsin`.
    pub displacements: Vec<Param>,
    /// `Ucos-Usin`: U11, U22, U33, U12, U13 and U23.
    pub tensors: Vec<Param>,
    pub crenel: Option<Crenel>,
}

/// An atom that is there over a part of the wave alone.
#[derive(Clone, Debug, PartialEq)]
pub struct Crenel {
    pub centre: Param,
    pub width: Param,
    /// `Leg`: x, y and z for each order of the polynomials from 1.
    pub positions: Vec<Param>,
    /// `LegU`: the same of the tensor.
    pub tensors: Vec<Param>,
}

/// What stands where `N_t` is 4; the type of the atom says what it is.
#[derive(Clone, Debug, PartialEq)]
pub struct Object {
    /// f1 to f14.
    pub values: Vec<Param>,
    /// With the type `SASH`.
    pub harmonics: Option<Harmonics>,
}

/// What stands where `N_t` is 4 or 5 in a phase with moments; the type of the atom says what it is.
#[derive(Clone, Debug, PartialEq)]
pub struct Density {
    pub values: Vec<Param>,
    /// Powers of the radius for `MULT`; `n` and the radial model for an orbital, with a second `n`
    /// before the model for `DISP`; none for `MPOL`.
    pub exponents: Option<At<Vec<i32>>>,
    /// None for `MPOL`.
    pub frame: Option<At<Axes>>,
}

/// Axes of a density.
#[derive(Clone, Debug, PartialEq)]
pub enum Axes {
    /// An angle in degrees and the direction in the cell that the usual axes are turned about.
    Turned([Number; 4]),
    /// Two axes along the lines from the first atom to the second and from the third to the fourth.
    Atoms { axes: [i32; 2], names: [String; 4] },
}

#[derive(Clone, Debug, PartialEq)]
pub struct Harmonics {
    /// Cubic harmonics (`klj`) and not `ylmp`.
    pub cubic: bool,
    /// Axes of the harmonics.
    pub axes: At<Vec<Number>>,
    /// `l j` or `l m p`.
    pub indices: Vec<Vec<i32>>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Moment {
    /// `Mag Vek`; in superspace the number of harmonics and 0.
    pub numbers: At<[i32; 2]>,
    /// `Rx Ry Rz Ix Iy Iz`, `Rm Rphi Rthet Im Iphi Ithet` or the coefficients of basis functions,
    /// and after them `MagPh`; of a cone `Mom Phic Phase`, then `Phi Theta` of the axis and five
    /// without use; empty for an atom without moment. In superspace the mean moment along the axes
    /// or as `R Phi Theta`, then for each harmonic the amplitudes of cosine and sine.
    pub values: Vec<Param>,
    pub spherical: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Rigid {
    /// P9 to P11, the place in the body.
    pub own: [Param; 3],
    /// For a Z-matrix: the atoms, counted from 1, that distance, angle and torsion refer to.
    pub to: [i32; 3],
    /// On the first atom of a body.
    pub head: Option<BodyHead>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BodyHead {
    pub placement: Placement,
    /// Whether angles are in degrees and not in radians.
    pub degrees: bool,
    pub kind: Internal,
}

/// What P9 to P11 are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Internal {
    Spherical,
    Cartesian,
    Cylindrical,
    ZMatrix,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Contribution {
    pub control: At<ContributionControl>,
    pub orientation: At<Orientation>,
    pub sample: Sample,
    pub strain_model: At<i32>,
    pub widths: Widths,
    pub size_model: At<i32>,
    /// `LorSiz` of the harmonics of a superspace phase after the first, there with size model 8.
    pub broadening: Vec<Param>,
    /// Ur, Vr, Wr, Eta0r, Xr of the split pseudo-Voigt function, `Npr` = 11.
    pub right: Vec<Param>,
    pub cell: Cell,
    pub shape: Shape,
    /// Zero_ph, SyCos_ph and SySin_ph, there with `Ph_Shift` 1.
    pub shifts: Vec<Param>,
    /// There with `Nor` 2 and 3, whose directions take the place of Pref1 and Pref2.
    pub poles: Option<Poles>,
    /// There with time of flight; `widths` are then zero, and `shape` but for the orientation.
    pub flight: Option<FlightProfile>,
    /// Whether the file has `S_L D_L`, which are zero otherwise.
    pub axial: bool,
    /// Whether the file has `alph0t` to `beta1t`, which are zero otherwise.
    pub thermal: bool,
    /// U2, V2, W2, there when `Ratio` is negative.
    pub second: Vec<Param>,
    /// SHP1 and SHP2, there when `Npr` is 4 or above 7.
    pub shape_more: Vec<Param>,
    /// Lines 34 to 38 and special reflections: shifts, sizes and strains that depend on hkl.
    pub anisotropic: Vec<Block>,
    /// There in a list; of the other values it has only the cell.
    pub list: Option<ListScale>,
}

impl Contribution {
    /// The blocks that move or widen reflections.
    pub(crate) fn broadening_blocks(&self) -> impl Iterator<Item = &Block> {
        let blocks = self.anisotropic.iter();
        blocks.filter(|block| !matches!(block, Block::Texture(..)))
    }

    pub(crate) fn texture(&self) -> Option<(usize, &[HarmonicTerm])> {
        self.anisotropic.iter().find_map(|block| match block {
            Block::Texture(highest, terms) => Some((highest.line, &terms[..])),
            _ => None,
        })
    }
}

/// The scales of the domains of integrated intensities.
#[derive(Clone, Debug, PartialEq)]
pub enum DomainScales {
    /// One of each domain, six or more.
    Each(Vec<Param>),
    /// One of the crystal, and the shares of all domains but the last, which is the rest.
    Shares(Param, Vec<Param>),
}

impl DomainScales {
    pub fn first(&self) -> Param {
        match self {
            Self::Each(scales) => scales[0],
            Self::Shares(scale, _) => *scale,
        }
    }

    /// How many numbers stand on each line of a scale and the shares of `domains` domains: six,
    /// and a seventh rather than one on a line of its own.
    pub(crate) fn lines_of_shares(domains: usize) -> Vec<usize> {
        let mut left = domains + 1;
        let mut lines = Vec::new();
        while left > 0 {
            let here = if left == 7 { 7 } else { left.min(6) };
            lines.push(here);
            left -= here;
        }
        lines
    }
}

/// What takes the place of the profile when the pattern is a list.
#[derive(Clone, Debug, PartialEq)]
pub struct ListScale {
    pub domains: DomainScales,
    pub extinction: ListExtinction,
    pub model: At<i32>,
    /// `x-Lambda/2`, and up to four values without a meaning.
    pub half_wavelength: Vec<Param>,
    /// There when `Cry` is 4.
    pub simulated: Option<At<SimulatedList>>,
}

/// The list that the program calculates in place of reading one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SimulatedList {
    pub wavelength: Number,
    /// `itypd`: 2 for flipping ratios.
    pub kind: i32,
    pub power: i32,
    /// `Polarp` and `Polarm`.
    pub polarizations: [Number; 2],
    /// The rows of UB (Å⁻¹, without 2π), there when `UB_mat` is 1.
    pub orientation: Option<[[Number; 3]; 3]>,
}

/// A line of numbers, or one of values and one of their codewords.
#[derive(Clone, Debug, PartialEq)]
pub enum Block {
    Plain(At<Vec<Number>>),
    Coded(Vec<Param>),
    /// `Shift1 Shift2 Shift3 ModS`.
    Shifts(Vec<Param>, At<i32>),
    /// Values and codewords in turn on one line.
    Pairs(Vec<Param>),
    /// `h k l nvk` of a reflection and what it has of its own, in pairs.
    Special(At<Vec<Number>>, Vec<Param>),
    /// Preferred orientation in harmonics: `Lmax`, and the terms.
    Texture(At<i32>, Vec<HarmonicTerm>),
}

/// `Job` of a list with a wavelength for each reflection.
pub const WHITE: i32 = -1;
/// `Job` and `Jtyp` of electrons.
pub const ELECTRONS: i32 = 4;

/// `Nor` with several directions of preferred orientation about the scattering vector.
pub const SEVERAL: i32 = 2;
/// The same about the beam.
pub const BEAM: i32 = 3;
/// `Nor` with preferred orientation in harmonics.
pub const SERIES: i32 = 4;

#[derive(Clone, Debug, PartialEq)]
pub struct Poles {
    /// Of the integration about the beam.
    pub steps: Option<i32>,
    pub parts: Vec<At<Pole>>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pole {
    pub direction: [Number; 3],
    pub coefficient: Param,
    pub fraction: Param,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HarmonicTerm {
    /// l and n.
    pub degree: At<[i32; 2]>,
    pub coefficient: Param,
}

impl Block {
    #[must_use]
    pub fn line(&self) -> usize {
        match self {
            Self::Plain(values) | Self::Special(values, _) => values.line,
            Self::Texture(highest, _) => highest.line,
            Self::Coded(values) | Self::Shifts(values, _) | Self::Pairs(values) => {
                values.first().map_or(0, |v| v.line)
            }
        }
    }
}

/// Line 47: limits of a refined parameter.
#[derive(Clone, Debug, PartialEq)]
pub struct Limit {
    pub parameter: i32,
    pub low: Number,
    pub high: Number,
    pub step: Number,
    pub bound: i32,
    pub name: String,
}

/// A file that could be read.
#[derive(Clone, Debug)]
pub struct Reading {
    pub pcr: Pcr,
    /// Items in the file that the program does not read.
    pub remarks: Vec<Issue>,
}
