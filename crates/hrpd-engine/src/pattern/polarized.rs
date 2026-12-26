//! The two intensities of a flipping ratio.

use hrpd_magnetic::Polarized;

use super::*;
use crate::Flipping;
use crate::magnetic::By;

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
        let scattering = phase.amplitudes(&s, &phase.anomalous[phase.set[0]])?;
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
        let of_turned = |domain: &hrpd_magnetic::Domain| match (&of_atoms, domain.turns_atoms) {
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
                let (intensity, intensity_by, polarized) = match satellite {
                    Some(satellite) => {
                        let (strength, own) = now.polarized(&satellite, &domains, field)?;
                        (strength.intensity, strength.intensity_by, own)
                    }
                    None => Default::default(),
                };
                let Polarized {
                    along,
                    along_by,
                    handed,
                    handed_by,
                } = polarized;
                let ([re, im], nuclear_by) = match of_atoms {
                    _ if r >= main => Default::default(),
                    Some(sums) => (sums[r].value, &sums[r].slopes[..]),
                    None => (phase.partial[r].map(Complex64::from), &[][..]),
                };
                let nuclear = re + i * im;
                let kept = [nuclear + along, nuclear - along];
                let turned = intensity - along.norm_sqr();
                let mut by = vec![[0.0; CHANNELS]; columns];
                for (by, [re, im]) in by.iter_mut().zip(nuclear_by) {
                    let slope = re + i * im;
                    by[0] += 2.0 * (kept[0].conj() * slope).re;
                    by[2] += 2.0 * (kept[1].conj() * slope).re;
                }
                let slopes = intensity_by.iter().zip(&along_by).zip(&handed_by);
                for (targets, ((square, by_along), by_handed)) in now.targets.iter().zip(slopes) {
                    let by_turned = square - 2.0 * (along.conj() * by_along).re;
                    let slopes = [
                        2.0 * (kept[0].conj() * by_along).re,
                        by_turned + by_handed,
                        -2.0 * (kept[1].conj() * by_along).re,
                        by_turned - by_handed,
                    ];
                    for &(target, weight) in targets {
                        for (by, slope) in by[column(target)].iter_mut().zip(slopes) {
                            *by += weight * slope;
                        }
                    }
                }
                // Rounding leaves less than nothing where no spin is turned.
                let values = [
                    kept[0].norm_sqr(),
                    (turned + handed).max(0.0),
                    kept[1].norm_sqr(),
                    (turned - handed).max(0.0),
                ];
                Some((values, by))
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
                    let of = |c: usize| rows.iter().map(move |(_, by)| by[c][n]);
                    range.flat_map(of).collect()
                };
                Structure {
                    intensity: rows.iter().map(|(values, _)| values[n]).collect(),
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
