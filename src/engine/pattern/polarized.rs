//! The two intensities of a flipping ratio.

use crate::magnetic::{Polarized, Standing, Strength};

use super::*;
use crate::engine::Flipping;
use crate::engine::magnetic::By;

pub(super) const CHANNELS: usize = 4;

impl Model<'_> {
    /// The nuclear amplitude N and the magnetic one F⊥ of a crystal interfere:
    /// |N|² + |F⊥|² + 2 Re(N* P·F⊥) − i P·(F⊥* × F⊥) (Blume, Phys. Rev. 130 (1963) 1670; Halpern
    /// & Johnson, Phys. Rev. 55 (1939) 898). A beam is a mixture of spins along the field and
    /// against it, and either leaves with its spin kept, |N ± F⊥·P|², or turned: a structure for
    /// each of the four, in this order, since each has the extinction of its own, and then those of
    /// the next magnetic domain, and all of these for the next twin, which has the field along other
    /// axes. A satellite has no N, and there P·(F⊥* × F⊥) alone tells the two
    /// directions of the beam apart.
    ///
    /// Of a powder each is the mean over the crystals that have h along the scattering vector, with
    /// moments that keep their place to the field.
    pub(super) fn polarized(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
        flipping: &Flipping,
    ) -> Result<Vec<Structure>, EngineError> {
        let phase = &self.phases[p];
        let name = &self.setup.phases[p].name;
        let main = phase.hkl.len();
        let powder = (self.terms.list()).and_then(|list| flipping.of_powder(list.kind));
        let s: Vec<f64> = d[..main].iter().map(|d| 0.5 / d).collect();
        self.check_magnetic_tables(p, d, params)?;
        let now = self.waves(p, params)?;
        let now = now.expect("a phase with waves");
        let uniform = now.uniform();
        if uniform.is_none() && phase.satellites.is_empty() {
            return Err(unsupported(format!(
                "{name} has no moments with k = 0, so nothing of it interferes with the nuclei, \
                 and the list has none of its satellites"
            )));
        }
        let scattering = phase.amplitudes(
            (&s, self.last_peak(params)?),
            &phase.anomalous[phase.set[0]],
        )?;
        let (xyz, displacements) = (self.coordinates(p, params)?, self.displacements(p, params)?);
        let atoms = Atoms {
            xyz: &xyz,
            occupancy: &self.site_values(p, params, "occ")?,
            displacements: &displacements,
        };
        let domains = self.terms.domains(p);
        let sums = |hkl: &[[i32; 3]]| self.sums(p, (hkl, &s), params, &atoms, &scattering);
        let of_atoms = match flipping.listed_nuclei {
            true => None,
            false => Some(sums(&phase.hkl)?),
        };
        let sites = phase.sites.len();
        let layout = P1ParameterLayout { site_count: sites };
        let tensors = 6 + 5 * sites;
        let shells = tensors + 6 * sites;
        let first = shells + phase.shell_counts().iter().sum::<usize>();
        let columns = first + phase.waves.as_ref().map_or(0, |waves| waves.own().len());
        let column = |by: By| match by {
            By::Cell(i) => i,
            By::Coordinate(s, axis) => layout.coordinate(s, axis),
            By::Occupancy(s) => layout.occupancy(s),
            By::Isotropic(s) => layout.u_iso(s),
            By::Tensor(s, c) => tensors + 6 * s + c,
            By::Own(i) => first + i,
            By::Shell(i) => shells + i,
        };
        let i = Complex64::i();
        let anisotropic = phase.sites.iter().any(|site| site.tensors.is_some());
        // An arrangement that is turned with its atoms has their part at the same indices as that
        // of its moments.
        let of_turned = |domain: &crate::magnetic::Domain| match (&of_atoms, domain.turns_atoms) {
            (Some(_), true) => {
                let turned = |hkl: &[i32; 3]| {
                    std::array::from_fn(|j| (0..3).map(|i| hkl[i] * domain.rotation[i][j]).sum())
                };
                let hkl: Vec<[i32; 3]> = phase.hkl.iter().map(turned).collect();
                sums(&hkl).map(Some)
            }
            _ => Ok(None),
        };
        let of_turned = domains.iter().map(of_turned);
        let of_turned = of_turned.collect::<Result<Vec<_>, _>>()?;
        let mut structures = Vec::new();
        let each = (flipping.fields())
            .flat_map(|field| (of_turned.iter().enumerate()).map(move |own| (field, own)));
        for (field, (number, own)) in each {
            let of_atoms = own.as_ref().or(of_atoms.as_ref());
            let rows = execution().map_ordered(d.len(), 4, |r| {
                let satellite = match r.checked_sub(main) {
                    Some(own) => Some(Satellite {
                        domain: number,
                        multiplicity: 1,
                        ..phase.satellites[own]
                    }),
                    None => uniform.map(|wave| Satellite {
                        hkl: phase.hkl[r],
                        wave,
                        order: 1,
                        spacing: d[r],
                        multiplicity: 1,
                        domain: number,
                    }),
                };
                let of_moments = match (satellite, powder) {
                    (None, _) => OfMoments::default(),
                    (Some(own), None) => now.polarized(&own, &domains, field)?.into(),
                    (Some(own), Some(sine)) => {
                        OfMoments::of_powder(now.standing(&own, &domains, field)?, sine)
                    }
                };
                let OfMoments {
                    along,
                    along_by,
                    apart,
                    turned,
                    rounding,
                    square,
                } = of_moments;
                let ([re, im], nuclear_by, terms) = match of_atoms {
                    _ if r >= main => Default::default(),
                    Some(sums) => (sums[r].value, &sums[r].slopes[..], sums[r].terms),
                    None => (
                        phase.partial[r].map(Complex64::from),
                        &[][..],
                        Summands::default(),
                    ),
                };
                let nuclear = re + i * im;
                let kept = [nuclear + along, nuclear - along];
                let mut by = vec![[0.0; CHANNELS]; columns];
                for (by, [re, im]) in by.iter_mut().zip(nuclear_by) {
                    let slope = re + i * im;
                    by[0] += 2.0 * (kept[0].conj() * slope).re;
                    by[2] += 2.0 * (kept[1].conj() * slope).re;
                }
                let slopes = along_by.iter().zip(&apart.1).zip(&turned.1);
                for (targets, ((by_along, by_apart), by_turned)) in now.targets.iter().zip(slopes) {
                    let slopes = [
                        2.0 * (kept[0].conj() * by_along).re + by_apart,
                        by_turned[0],
                        -2.0 * (kept[1].conj() * by_along).re + by_apart,
                        by_turned[1],
                    ];
                    for &(target, weight) in targets {
                        for (by, slope) in by[column(target)].iter_mut().zip(slopes) {
                            *by += weight * slope;
                        }
                    }
                }
                // Rounding leaves less than nothing where no spin is turned.
                let mut values = [
                    kept[0].norm_sqr() + apart.0,
                    turned.0[0].max(0.0),
                    kept[1].norm_sqr() + apart.0,
                    turned.0[1].max(0.0),
                ];
                let count = phase.multiplicity[r] as f64;
                // The part along the field is taken from the square of the whole.
                let of_turned = rounding * (rounding + 2.0 * square.max(0.0).sqrt());
                let of_kept = (terms.rounding() + rounding).powi(2)
                    + if powder.is_some() { of_turned } else { 0.0 };
                let mut roundings = [of_kept, of_turned, of_kept, of_turned];
                for value in
                    (values.iter_mut().chain(&mut roundings)).chain(by.iter_mut().flatten())
                {
                    *value *= count;
                }
                Some((values, roundings, by))
            });
            let rows = rows
                .into_iter()
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| {
                    unsupported(format!(
                        "{name} has no flipping ratios for a field along {:?}",
                        field
                    ))
                })?;
            let channel = |n: usize| {
                let taken = |range: std::ops::Range<usize>| -> Vec<f64> {
                    let of = |c: usize| rows.iter().map(move |(_, _, by)| by[c][n]);
                    range.flat_map(of).collect()
                };
                Structure {
                    intensity: rows.iter().map(|(values, _, _)| values[n]).collect(),
                    rounding: rows.iter().map(|(_, own, _)| own[n]).collect(),
                    derivatives: taken(0..tensors),
                    by_tensor: taken(tensors..if anisotropic { shells } else { tensors }),
                    by_own: taken(first..columns),
                    by_shell: taken(shells..first),
                    by_fault: Vec::new(),
                }
            };
            structures.extend((0..CHANNELS).map(channel));
        }
        Ok(structures)
    }
}

/// What the moments bring to the four intensities, with the derivatives behind each.
#[derive(Default)]
struct OfMoments {
    /// What interferes with N.
    along: Complex64,
    along_by: Vec<Complex64>,
    /// What more is kept than |N ± `along`|², where that is a mean over crystals.
    apart: (f64, Vec<f64>),
    /// With the spin turned, from along the field and from against it.
    turned: ([f64; 2], Vec<[f64; 2]>),
    /// Of an amplitude.
    rounding: f64,
    /// Of the whole amplitude.
    square: f64,
}

impl From<(Strength, Polarized)> for OfMoments {
    fn from((strength, own): (Strength, Polarized)) -> Self {
        let turned = |square: f64, handed: f64| [square + handed, square - handed];
        let slopes = strength.intensity_by.iter().zip(&own.along_by);
        let by = slopes.zip(&own.handed_by).map(|((square, by), handed)| {
            turned(square - 2.0 * (own.along.conj() * by).re, *handed)
        });
        Self {
            apart: (0.0, vec![0.0; own.along_by.len()]),
            turned: (
                turned(strength.intensity - own.along.norm_sqr(), own.handed),
                by.collect(),
            ),
            along: own.along,
            along_by: own.along_by,
            rounding: strength.rounding.sqrt(),
            square: strength.intensity,
        }
    }
}

impl OfMoments {
    /// With α from the field to the scattering vector and F = F∥ + F_t to the field, at every angle
    /// about it: ⟨P·F⊥⟩ = F∥ sin²α, ⟨|P·F⊥|²⟩ = |F∥|² sin⁴α + ½|F_t|² sin²α cos²α and
    /// ⟨|F⊥|²⟩ = |F∥|² sin²α + |F_t|² (1 − ½ sin²α). The handed part of h is the opposite of that
    /// of −h, which is in the same line.
    fn of_powder(own: Standing, sine: f64) -> Self {
        let apart = 0.5 * sine * (1.0 - sine);
        let across = 1.0 - 0.5 * sine - apart;
        // By |F∥|² and |F_t|².
        let parts = |along: f64, square: f64| {
            let rest = square - along;
            let turned = sine * (1.0 - sine) * along + across * rest;
            (apart * rest, [turned; 2])
        };
        let (apart, turned) = parts(own.along.norm_sqr(), own.square);
        let by = own.along_by.iter().zip(&own.square_by);
        let by = by.map(|(by, square)| parts(2.0 * (own.along.conj() * by).re, *square));
        let (apart_by, turned_by) = by.unzip();
        Self {
            along: sine * own.along,
            along_by: own.along_by.iter().map(|by| sine * by).collect(),
            apart: (apart, apart_by),
            turned: (turned, turned_by),
            rounding: own.rounding,
            square: own.square,
        }
    }
}

/// The share of each of the four structures in a beam of a polarization along the field.
pub(super) fn shares(polarization: f64) -> [f64; CHANNELS] {
    let [along, against] = [0.5 * (1.0 + polarization), 0.5 * (1.0 - polarization)];
    [along, along, against, against]
}

/// The structure that stands in for one of the four at the opposite scattering vector, where the
/// part that depends on the hand has the other sign.
pub(super) fn opposite(channel: usize) -> usize {
    match channel {
        1 => 3,
        3 => 1,
        kept => kept,
    }
}

/// The ratio of the first half of the points to the second, which is behind it.
pub(super) fn ratio(own: Evaluation) -> Result<Evaluation, EngineError> {
    let (up, down) = own.y.split_at(own.y.len() / 2);
    if let Some(n) = down.iter().position(|down| *down <= 0.0) {
        return Err(unsupported(format!(
            "ratio {} is over an intensity of zero",
            n + 1
        )));
    }
    let y: Vec<f64> = up.iter().zip(down).map(|(up, down)| up / down).collect();
    let columns = own.columns.into_iter().map(|column| {
        let (by_up, by_down) = column.values.split_at(y.len());
        let slopes = by_up.iter().zip(by_down).zip(y.iter().zip(down));
        let values = slopes.map(|((by_up, by_down), (y, down))| {
            let slope = by_up - y * by_down;
            // What changes both alike, as the scale does, leaves its rounding.
            let is_rounding = slope.abs() <= 1.0e-12 * by_up.abs();
            if is_rounding { 0.0 } else { slope / down }
        });
        Column {
            start: 0,
            values: values.collect(),
        }
    });
    Ok(Evaluation {
        columns: columns.collect(),
        background: vec![0.0; y.len()],
        reflections: own.reflections,
        y,
    })
}
