//! The two intensities of a flipping ratio.

use hrpd_magnetic::Polarized;

use super::*;
use crate::Flipping;
use crate::magnetic::By;

impl Model<'_> {
    /// At k = 0 the nuclear amplitude N and the magnetic one F⊥ of a crystal interfere:
    /// |N|² + |F⊥|² + 2 Re(N* P·F⊥) − i P·(F⊥* × F⊥) (Blume, Phys. Rev. 130 (1963) 1670; Halpern
    /// & Johnson, Phys. Rev. 55 (1939) 898), with P along the field for the first structure and
    /// against it for the second.
    pub(super) fn polarized(
        &self,
        p: usize,
        d: &[f64],
        params: &Params,
        flipping: &Flipping,
    ) -> Result<Vec<Structure>, EngineError> {
        let phase = &self.phases[p];
        let name = &self.setup.phases[p].name;
        let s: Vec<f64> = d.iter().map(|d| 0.5 / d).collect();
        self.check_magnetic_tables(p, d, params)?;
        let now = self.waves(p, params)?;
        let wave = now.as_ref().and_then(Now::uniform);
        let (Some(now), Some(wave)) = (now, wave) else {
            return Err(unsupported(format!(
                "{name} has no moments with k = 0, so nothing of it interferes with the nuclei"
            )));
        };
        let scattering = phase.amplitudes(&s, &phase.anomalous[phase.set[0]])?;
        let (xyz, displacements) = (self.coordinates(p, params)?, self.displacements(p, params)?);
        let atoms = Atoms {
            xyz: &xyz,
            occupancy: &self.site_values(p, params, "occ")?,
            displacements: &displacements,
        };
        let sums = self.sums(p, &s, params, &atoms, &scattering)?;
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
        let spins = [
            flipping.polarization,
            -flipping.polarization * flipping.flipper,
        ];
        let i = Complex64::i();
        let rows = execution().map_ordered(d.len(), 4, |r| {
            let satellite = Satellite {
                hkl: phase.hkl[r],
                wave,
                order: 1,
                spacing: d[r],
                multiplicity: 1,
            };
            let (strength, polarized) = now.polarized(&satellite, flipping.field)?;
            let Polarized {
                along,
                along_by,
                handed,
                handed_by,
            } = polarized;
            let [re, im] = sums[r].value;
            let nuclear = re + i * im;
            // Of the sum of the squares and of what goes with P.
            let mut by = vec![[0.0; 2]; columns];
            for (by, [re, im]) in by.iter_mut().zip(&sums[r].slopes) {
                let slope = re + i * im;
                by[0] += 2.0 * (nuclear.conj() * slope).re;
                by[1] += 2.0 * (slope.conj() * along).re;
            }
            let slopes = strength.intensity_by.iter().zip(&along_by).zip(&handed_by);
            for (targets, ((square, along), handed)) in now.targets.iter().zip(slopes) {
                for &(target, weight) in targets {
                    let by = &mut by[column(target)];
                    by[0] += weight * square;
                    by[1] += weight * (2.0 * (nuclear.conj() * along).re + handed);
                }
            }
            let square = nuclear.norm_sqr() + strength.intensity;
            let with_spin = 2.0 * (nuclear.conj() * along).re + handed;
            Some((square, with_spin, by))
        });
        let rows = rows
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| {
                unsupported(format!(
                    "{name} has no flipping ratios for a field along {:?}",
                    flipping.field
                ))
            })?;
        let anisotropic = phase.sites.iter().any(|site| site.tensors.is_some());
        let state = |spin: f64| {
            let taken = |range: std::ops::Range<usize>| -> Vec<f64> {
                let of = |c: usize| rows.iter().map(move |(.., by)| by[c][0] + spin * by[c][1]);
                range.flat_map(of).collect()
            };
            Structure {
                intensity: rows
                    .iter()
                    .map(|(sum, with, _)| sum + spin * with)
                    .collect(),
                derivatives: taken(0..tensors),
                by_tensor: taken(tensors..if anisotropic { shells } else { tensors }),
                by_own: taken(first..columns),
                by_shell: taken(shells..first),
            }
        };
        Ok(spins.map(state).into())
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
