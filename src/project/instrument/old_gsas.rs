//! Instrument parameter files of the first GSAS. Functions and units after its manual (Larson &
//! Von Dreele, LAUR 86-748, 2004), "Profile Functions" and "Incident Intensity Functions".

use crate::engine::{IncidentSpectrum, PulseShape, TermSpec, TimeOfFlight};
use crate::io::{GsasBank, GsasIncident, GsasProfile, read_gsas_instrument};

use super::{Given, Second, chosen, halved};
use crate::project::create::{Beam, Instrument, Polarization, Widths};
use crate::project::{Command, Snapshot, specs};

const ANGLES: [&[&str]; 5] = [
    &["GU", "GV", "GW", "asym", "F1", "F2"],
    &[
        "GU", "GV", "GW", "LX", "LY", "trns", "asym", "shft", "GP", "stec", "ptec", "sfec", "L11",
        "L22", "L33", "L12", "L13", "L23",
    ],
    &[
        "GU", "GV", "GW", "GP", "LX", "LY", "S/L", "H/L", "trns", "shft", "stec", "ptec", "sfec",
        "L11", "L22", "L33", "L12", "L13", "L23",
    ],
    &[
        "GU", "GV", "GW", "GP", "LX", "ptec", "trns", "shft", "sfec", "S/L", "H/L", "eta",
    ],
    &[
        "GU", "GV", "GW", "GP", "LX", "LY", "S/L", "H/L", "trns", "shft", "stec", "ptec", "sfec",
        "D11", "D22", "D33", "D12", "D13", "D23",
    ],
];

const TIMES: [&[&str]; 5] = [
    &[
        "alp-0", "alp-1", "bet-0", "bet-1", "sig-0", "sig-1", "sig-2", "s1ec", "s2ec", "rstr",
        "rsta", "rsca",
    ],
    &[
        "alp-0", "alp-1", "beta", "switch", "sig-0", "sig-1", "sig-2", "gam-0", "gam-1", "gam-2",
        "stec", "ptec", "difc", "difa", "zero",
    ],
    &[
        "alp", "bet-0", "bet-1", "sig-0", "sig-1", "sig-2", "gam-0", "gam-1", "gam-2", "g1ec",
        "g2ec", "gsf", "rstr", "rsta", "rsca", "L11", "L22", "L33", "L12", "L13", "L23",
    ],
    &[
        "alp", "bet-0", "bet-1", "sig-1", "sig-2", "gam-2", "g2ec", "gsf", "rstr", "rsta", "rsca",
        "eta",
    ],
    &[
        "alp", "bet-0", "bet-1", "sig-0", "sig-1", "sig-2", "gam-0", "gam-1", "gam-2", "g1ec",
        "g2ec", "gsf", "rstr", "rsta", "rsca", "D11", "D22", "D33", "D12", "D13", "D23",
    ],
];

/// The values of a bank of times of flight.
#[derive(Clone, Debug, PartialEq)]
pub struct Flight {
    /// Degrees.
    pub two_theta: Option<f64>,
    pub pulse: Option<PulseShape>,
    /// For data that were not divided by it.
    pub spectrum: Option<IncidentSpectrum>,
    /// By the names of the parameters of a pattern.
    pub values: Vec<(&'static str, f64)>,
}

/// The coefficients of a profile that are not used yet.
struct Left {
    kind: i32,
    values: Vec<(String, f64)>,
}

impl Left {
    /// The set that the instrument starts with.
    fn of(profiles: &[GsasProfile], names: [&[&str]; 5]) -> Result<Option<Self>, String> {
        let Some(first) = profiles.first() else {
            return Ok(None);
        };
        let kind = first.kind;
        let at = usize::try_from(kind).ok().and_then(|n| n.checked_sub(1));
        let own = at.and_then(|at| names.get(at));
        let own = own.ok_or_else(|| format!("a profile of type {kind} is not in the manual"))?;
        let values = first.coefficients.iter().enumerate().map(|(at, value)| {
            let name = own.get(at).map(|name| (*name).to_owned());
            (
                name.unwrap_or_else(|| format!("coefficient {}", at + 1)),
                *value,
            )
        });
        Ok(Some(Self {
            kind,
            values: values.collect(),
        }))
    }

    /// 0 for one that the type does not have.
    fn take(&mut self, name: &str) -> f64 {
        let at = self.values.iter().position(|own| own.0 == name);
        at.map_or(0.0, |at| self.values.remove(at).1)
    }

    fn note(&self) -> Option<String> {
        let used = self.values.iter().filter(|(_, value)| *value != 0.0);
        let words: Vec<String> = used.map(|(name, v)| format!("{name} = {v}")).collect();
        (!words.is_empty()).then(|| {
            let words = words.join(", ");
            format!("not used of the profile of type {}: {words}", self.kind)
        })
    }
}

pub(super) fn read(text: &str, bank: Option<usize>) -> Result<Given, String> {
    let file = read_gsas_instrument(text)?;
    let numbers: Vec<usize> = file.banks.iter().map(|bank| bank.number).collect();
    let bank = &file.banks[chosen(&numbers, bank)?];
    let mut given = match &*file.histogram {
        "PXCR" => angles(bank, Beam::Xray)?,
        "PNCR" => angles(bank, Beam::Neutron)?,
        "PNTR" => times(bank)?,
        kind => {
            return Err(format!(
                "HTYPE {kind} is not a powder pattern of one wavelength (PXCR, PNCR) or of times \
                 of flight (PNTR)"
            ));
        }
    };
    if let [_, others @ ..] = &bank.profiles[..]
        && !others.is_empty()
    {
        let kinds: Vec<String> = others.iter().map(|own| own.kind.to_string()).collect();
        given.notes.push(format!(
            "the first of its profiles is taken, not type {}",
            kinds.join(", ")
        ));
    }
    Ok(given)
}

fn angles(bank: &GsasBank, radiation: Beam) -> Result<Given, String> {
    let mut notes = Vec::new();
    let [first, other, zero] = bank.constants;
    let is_xray = radiation == Beam::Xray;
    let ratio = bank.ratio.filter(|ratio| is_xray && *ratio > 0.0);
    let second = (other > 0.0 && other.to_bits() != first.to_bits()).then_some(other);
    if let (Some(second), None) = (second, ratio) {
        notes.push(format!(
            "the second wavelength {second} is left out: the file does not say how strong it is"
        ));
    }
    let mut polarization = None;
    if let Some(p) = bank.polarization.filter(|_| is_xray) {
        // The manual lists its functions without their numbers. Files of beams known to be
        // polarized have 0 for the first, p + (1 - p) cos²2θ.
        match bank.polarization_kind {
            0 if (0.0..=1.0).contains(&p) => polarization = Some(Polarization::Fraction(p)),
            kind => notes.push(format!(
                "the polarization {p} of type {kind} is left out: give the polarized fraction \
                 yourself"
            )),
        }
    }
    if (bank.incident.as_ref()).is_some_and(|own| own.kind != 0) {
        notes.push("the incident intensity by angle is left out".into());
    }
    let mut widths = None;
    let mut axial = None;
    if let Some(mut left) = Left::of(&bank.profiles, ANGLES)? {
        let [u, v, w] = ["GU", "GV", "GW"].map(|name| left.take(name) / 1.0e4);
        let [x, y] = ["LX", "LY"].map(|name| left.take(name) / 100.0);
        widths = Some(Widths { u, v, w, x, y });
        notes.push(
            "U V W are in deg² and X Y in deg, a ten thousandth and a hundredth of GU GV GW and \
             LX LY in the file"
                .into(),
        );
        axial = halved(
            ["S/L", "H/L"].map(|name| left.take(name)),
            &mut notes,
            "S/L and H/L",
        );
        notes.extend(left.note());
    }
    Ok(Given {
        instrument: Instrument {
            radiation: Some(radiation),
            polarization,
            axial,
            widths,
            zero: Some(zero / 100.0),
            ..Instrument::default()
        },
        wavelength: Some(first),
        second: second
            .zip(ratio)
            .map(|(wavelength, ratio)| Second { wavelength, ratio }),
        notes,
        ..Given::default()
    })
}

fn times(bank: &GsasBank) -> Result<Given, String> {
    let mut notes = Vec::new();
    let [dif_c, dif_a, zero] = bank.constants;
    let mut values = vec![
        ("difC", dif_c),
        ("difA", dif_a),
        ("zero", zero),
        ("difB", 0.0),
    ];
    let mut pulse = None;
    if let Some(mut left) = Left::of(&bank.profiles, TIMES)? {
        let is_ikeda = left.kind == 2;
        pulse = Some(match is_ikeda {
            true => PulseShape::IkedaCarpenter,
            false => PulseShape::BackToBack,
        });
        values.extend([
            ("alpha0", left.take("alp-0")),
            ("alpha1", left.take("alp-1") + left.take("alp")),
            ("beta0", left.take("bet-0") + left.take("beta")),
        ]);
        match is_ikeda {
            true => values.push(("kappa", left.take("switch"))),
            false => values.extend([
                ("beta1", left.take("bet-1")),
                ("alphaQ", 0.0),
                ("betaQ", 0.0),
            ]),
        }
        values.extend([
            ("sigma0", left.take("sig-0")),
            ("sigma1", left.take("sig-1")),
            ("sigma2", left.take("sig-2")),
            ("sigma_over_d2", 0.0),
            ("sigma_times_d", 0.0),
            ("gamma0", left.take("gam-0")),
            ("gamma1", left.take("gam-1")),
            ("gamma2", left.take("gam-2")),
        ]);
        notes.extend(left.note());
    }
    let two_theta = bank.two_theta.map(f64::abs);
    let two_theta = two_theta.filter(|angle| *angle > 0.0 && *angle < 180.0);
    if two_theta.is_none() {
        notes.push("the file has no angle of the bank: that of the pattern stays".into());
    }
    let spectrum = match bank.incident.as_ref().filter(|own| own.kind != 0) {
        None => None,
        Some(own) => match incident(own) {
            Ok(own) => {
                notes.push("its incident intensity is for data that were not divided by it".into());
                Some(own)
            }
            Err(reason) => {
                notes.push(format!("the incident intensity is left out: {reason}"));
                None
            }
        },
    };
    let radiation = Some(Beam::Neutron);
    Ok(Given {
        instrument: Instrument {
            radiation,
            ..Instrument::default()
        },
        flight: Some(Flight {
            two_theta,
            pulse,
            spectrum,
            values,
        }),
        notes,
        ..Given::default()
    })
}

/// Of a table of the functions for which BraggFit has no formula.
const POINTS: u32 = 400;

fn incident(own: &GsasIncident) -> Result<IncidentSpectrum, String> {
    let [from, to] = own.range;
    if !(from >= 0.0 && to > from) {
        return Err("it has no range of times".into());
    }
    let mut p = own.coefficients.clone();
    if p.is_empty() || p.len() > 12 {
        return Err("it has 1 to 12 coefficients".into());
    }
    p.resize(12, 0.0);
    // Towards a time of 0 the functions of 1/T have no end.
    let from = from.max(to / 1000.0);
    if own.kind == 4 {
        return Ok(IncidentSpectrum::Coefficients {
            range: [1000.0 * from, 1000.0 * to],
            coefficients: std::array::from_fn(|at| p[at]),
        });
    }
    // P4 exp(-P5 T²) + P6 exp(-P7 T³) + …
    let falls = |t: f64| -> f64 {
        let pairs = p[3..11].as_chunks::<2>().0.iter().zip(2..);
        pairs
            .map(|(own, power)| own[0] * (-own[1] * t.powi(power)).exp())
            .sum()
    };
    let chebyshev = |x: f64| {
        let (mut now, mut next, mut sum) = (1.0, x, 0.0);
        for own in &p {
            sum += own * now;
            (now, next) = (next, 2.0 * x * next - now);
        }
        sum
    };
    let at = |t: f64| match own.kind {
        1 => Some(p[0] + p[1] * (-p[2] * t).exp() + falls(t)),
        2 => Some(p[0] + p[1] / t.powi(5) * (-p[2] / (t * t)).exp() + falls(t)),
        3 => Some(chebyshev(2.0 / t - 1.0)),
        5 => Some(chebyshev(t / 10.0)),
        _ => None,
    };
    let mut table = Vec::new();
    for step in 0..POINTS {
        let share = f64::from(step) / f64::from(POINTS - 1);
        let t = from * (to / from).powf(share);
        let value = at(t).ok_or_else(|| format!("it is of type {}", own.kind))?;
        if !(value > 0.0 && value.is_finite()) {
            return Err(format!("it is not above 0 at {t:.3} ms"));
        }
        table.push([1000.0 * t, value]);
    }
    Ok(IncidentSpectrum::Table(table))
}

impl Flight {
    pub(super) fn commands(
        &self,
        snapshot: &Snapshot,
        pattern: &str,
    ) -> Result<Vec<Command>, String> {
        let mut patterns = snapshot.experiment.patterns.iter();
        let member = patterns.find(|own| own.name == pattern);
        let member = member.ok_or_else(|| format!("there is no pattern {pattern}"))?;
        let mut terms = specs(&member.setup).map_err(|error| error.to_string())?;
        let before = TimeOfFlight::of(&member.setup).ok_or("no bank")?;
        let mut bank = before.clone();
        if let Some(angle) = self.two_theta {
            bank.two_theta = angle;
        }
        if let Some(pulse) = self.pulse {
            bank.pulse = pulse;
        }
        if self.spectrum.is_some() {
            bank.spectrum.clone_from(&self.spectrum);
        }
        let mut commands = Vec::new();
        if bank != before {
            for term in &mut terms {
                if let TermSpec::TimeOfFlight(own) = term {
                    own.clone_from(&bank);
                }
            }
            commands.push(Command::SetTerms {
                pattern: pattern.to_owned(),
                terms,
            });
        }
        commands.extend(self.values.iter().map(|(name, value)| Command::Set {
            name: format!("{pattern}/{name}"),
            value: *value,
        }));
        Ok(commands)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(is: f64, expected: f64) {
        assert!(
            (is - expected).abs() < 1e-12 * expected.abs().max(1.0),
            "{is} for {expected}"
        );
    }

    fn file(kind: &str, constants: &str, more: &str) -> String {
        format!("INS   BANK      1\nINS   HTYPE   {kind}\nINS  1 ICONS{constants}\n{more}")
    }

    const LAB: &str = "  1.540600  1.544400      -2.5         0      0.75    0      0.45";

    #[test]
    fn a_laboratory_diffractometer_is_converted_as_by_hand() {
        let more = "INS  1PRCF1     3    8   0.00500\n\
                    INS  1PRCF11   0.300000E+01  -0.200000E+01   0.400000E+01   0.600000E+00\n\
                    INS  1PRCF12   0.150000E+01   0.250000E+01   0.200000E-01   0.300000E-01\n\
                    INS  1PRCF2     1    2   0.00500\n\
                    INS  1PRCF21   0.700000E+01   0.800000E+01\n";
        let given = read(&file("PXCR", LAB, more), None).unwrap();
        let own = &given.instrument;
        assert_eq!(own.radiation, Some(Beam::Xray));
        assert_eq!(own.polarization, Some(Polarization::Fraction(0.75)));
        assert_eq!(
            (given.wavelength, own.axial),
            (Some(1.5406), Some([0.02, 0.03]))
        );
        let second = given.second.unwrap();
        assert_eq!((second.wavelength, second.ratio), (1.5444, 0.45));
        near(own.zero.unwrap(), -0.025);
        let w = own.widths.unwrap();
        for (is, expected) in [w.u, w.v, w.w, w.x, w.y]
            .into_iter()
            .zip([3e-4, -2e-4, 4e-4, 0.015, 0.025])
        {
            near(is, expected);
        }
        let notes = given.notes.join("\n");
        assert!(notes.contains("GP = 0.6"), "{notes}");
        assert!(notes.contains("not type 1"), "{notes}");
    }

    #[test]
    fn the_order_of_the_coefficients_goes_by_the_type() {
        let profile = |kind: i32| {
            let more = format!(
                "INS  1PRCF1{kind:>6}   12   0.00500\n\
                 INS  1PRCF11{:>15}{:>15}{:>15}{:>15}\n\
                 INS  1PRCF12{:>15}{:>15}{:>15}{:>15}\n\
                 INS  1PRCF13{:>15}{:>15}{:>15}{:>15}\n",
                1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12
            );
            let given = read(&file("PNCR", "      1.91", &more), None).unwrap();
            let w = given.instrument.widths.unwrap();
            (w.x, w.y, given.instrument.axial)
        };
        assert_eq!(profile(1), (0.0, 0.0, None));
        assert_eq!(profile(2), (0.04, 0.05, None));
        assert_eq!(profile(3), (0.05, 0.06, Some([7.0, 8.0])));
        assert_eq!(profile(4), (0.05, 0.0, Some([10.0, 11.0])));
        assert_eq!(profile(5), (0.05, 0.06, Some([7.0, 8.0])));
    }

    #[test]
    fn what_a_file_leaves_open_is_said() {
        let lines = "  1.540600  1.544400       0.0         0      0.75    1       0.0";
        let given = read(&file("PXCR", lines, ""), None).unwrap();
        assert_eq!(given.instrument.polarization, None);
        assert_eq!((given.second, given.instrument.widths), (None, None));
        let notes = given.notes.join("\n");
        assert!(
            notes.contains("0.75 of type 1") && notes.contains("1.5444"),
            "{notes}"
        );
        for kind in ["SXCR", "PXER"] {
            assert!(read(&file(kind, LAB, ""), None).unwrap_err().contains(kind));
        }
        let odd = "INS  1PRCF1     7    1   0.00500\nINS  1PRCF11   0.300000E+01\n";
        assert!(
            read(&file("PXCR", LAB, odd), None)
                .unwrap_err()
                .contains("type 7")
        );
    }

    const BANK: &str = "   4800.50     -1.50      3.25";

    fn flight(more: &str) -> (Flight, String) {
        let given = read(&file("PNTR", BANK, more), None).unwrap();
        (given.flight.unwrap(), given.notes.join("\n"))
    }

    #[test]
    fn banks_of_times_keep_their_units() {
        let more = "INS  1BNKPAR    1.0000    -90.00\n\
                    INS  1PRCF1     3   10   0.00500\n\
                    INS  1PRCF11   0.100000E+01   0.200000E+01   0.300000E+01   0.400000E+01\n\
                    INS  1PRCF12   0.500000E+01   0.600000E+01   0.700000E+01   0.800000E+01\n\
                    INS  1PRCF13   0.900000E+01   0.110000E+02\n";
        let (own, notes) = flight(more);
        assert_eq!(own.pulse, Some(PulseShape::BackToBack));
        assert_eq!(own.two_theta, Some(90.0));
        let value = |name| own.values.iter().find(|v| v.0 == name).unwrap().1;
        let names = [
            "difC", "difA", "zero", "alpha0", "alpha1", "beta0", "beta1", "sigma0", "sigma1",
            "sigma2", "gamma0", "gamma1", "gamma2",
        ];
        let expected = [
            4800.5, -1.5, 3.25, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
        ];
        assert_eq!(names.map(value), expected);
        assert!(notes.contains("g1ec = 11"), "{notes}");

        let (own, _) = flight(&more.replace("     3   10", "     2   10"));
        assert_eq!(own.pulse, Some(PulseShape::IkedaCarpenter));
        let value = |name| own.values.iter().find(|v| v.0 == name).unwrap().1;
        assert_eq!(
            ["alpha1", "beta0", "kappa", "sigma0", "gamma2"].map(value),
            [2.0, 3.0, 4.0, 5.0, 11.0]
        );
    }

    #[test]
    fn incident_intensities_are_those_of_the_manual() {
        let own = |kind: i32, coefficients: &[f64]| {
            incident(&GsasIncident {
                kind,
                range: [1.0, 20.0],
                coefficients: coefficients.to_vec(),
            })
        };
        let last = |of: Result<IncidentSpectrum, String>| match of.unwrap() {
            IncidentSpectrum::Table(table) => *table.last().unwrap(),
            other @ IncidentSpectrum::Coefficients { .. } => panic!("{other:?}"),
        };
        // At 20 ms.
        let p = [2.0, 3.0, 0.1, 5.0, 0.01, 7.0, 0.001];
        let tail = 5.0 * (-4f64).exp() + 7.0 * (-8f64).exp();
        near(last(own(1, &p))[1], 2.0 + 3.0 * (-2f64).exp() + tail);
        near(
            last(own(2, &p))[1],
            2.0 + 3.0 / 3.2e6 * (-0.1f64 / 400.0).exp() + tail,
        );
        near(
            last(own(3, &[4.0, 1.0, 0.5]))[1],
            4.0 - 0.9 + 0.5 * (2.0 * 0.81 - 1.0),
        );
        near(last(own(5, &[4.0, 1.0, 0.5]))[1], 4.0 + 2.0 + 0.5 * 7.0);
        let range = [1000.0, 20000.0];
        assert!(
            matches!(own(4, &p), Ok(IncidentSpectrum::Coefficients { range: r, .. }) if r == range)
        );
        assert!(own(3, &[1.0, 5.0]).unwrap_err().contains("above 0"));
        assert!(own(10, &p).unwrap_err().contains("type 10"));
    }
}
