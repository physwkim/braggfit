# Validation and known limits

- [Scripts](#scripts)
- [Before you refine](#before-you-refine)
- [Limits of the model](#limits-of-the-model)
- [Limits of Le Bail fits](#limits-of-le-bail-fits)
- [Results outside their allowed range](#results-outside-their-allowed-range)

Limits that belong to one function stand on its page.

## Scripts

Each checks the results against values known from elsewhere. Only the first fetches its data itself; the others need local data.

| Script | Checks |
|---|---|
| `scripts/validate-nist-660c.sh` | the certified lattice parameter on all 20 specimens |
| `scripts/validate-4b-sim.sh` | simulated 4B patterns |
| `scripts/validate-reference.sh` | physics terms against independent tables |
| `scripts/validate-public.py` | published real patterns |

How to call them is in [the commands](commands.md#the-commands-at-a-glance).

## Before you refine

- **Rebin** mythen-reduce data to 0.010° before refining: at 0.003° neighbouring bins of a merged 4B pattern correlate by 0.4 and the
  esds are too small by a factor of about 1.3; at 0.010° the correlation is 0.07.
- **Esds** assume independent bins and are not scaled for correlation.
- **Bins** wider than three times the narrowest FWHM are refused.
- **Shifts by mythen-reduce.** It shifts single lines by about 0.05–0.1 mdeg, depending on where its grid starts. In the simulated 4B
  pattern this moves `a` by about ±1 ppm, over ten times the esd.

## Limits of the model

- **Axial profile, incident beam.** The axial profile (Finger, Cox and Jephcoat) covers the diffracted beam only. Without Soller slits
  that limit the incident beam, as on the SRM 660c diffractometer, `a` comes out about 0.00017 Å high; simulation assigns 0.00013 Å of it
  to the incident beam.
- **Axial profile, accuracy.** It is accurate to 0.1 % of the peak height only while its span at the lowest line is below 24 times the
  FWHM. A refinement above that prints a warning.
- **Microabsorption.** Brindley's correction depends on particle sizes that are rarely known. In the CPD round robin mixture 2 widths for
  each phase bring all weight fractions within the limits, with or without it. The correction alone brings corundum within them and puts
  brucite 0.4 wt% below.
- **Slow convergence.** Where U, V, W leave no Gaussian width at some angle a refinement can creep: 65 iterations for one PbSO4 case,
  which was within 0.02 esd of the end after 13. One that is within 0.05 esd of the end ends as converged when 15 iterations have not
  brought more than that.
- **White beam.** The wavelengths of a list in a white beam are not refined.
- **Flipping ratios** are of one magnetic phase that is not in superspace, in lists of crystals or powder lines; powder patterns know no
  polarized beam. The moment search and the map of the moments take no ratios of a powder.
- **Extinction.** That of Becker and Coppens has one path for all reflections: paths of their own in a list are not read.

## Limits of Le Bail fits

- **No negative intensities.** Many reflections near zero bias the cell and the widths by up to 0.5 esd; a refinement with intensities
  held at zero prints a warning.
- **Lines beyond the ends.** A reflection centred up to one of its widths outside the data takes part, with a pulse one width beyond where
  1 % of its decay is left; those further out are left out with their tails, so end the data between lines.
- **Cut lines.** Where the data begin or end within a line, its Le Bail intensity comes from the part inside alone. A peak shape that does
  not describe the line then gives another intensity than the whole line would, by more than the esd says: on neutron times of flight with
  χ² = 2.2, up to 4 % of the highest peak at the first points, and 0.03 % once the shape is right.

## Results outside their allowed range

- **PbSO4 (Hill 1992) with neutrons:** O2 x and O3 y end up to 0.0002 outside the range of the round robin, 0.4 to 2 esd, alone and
  together with the X-rays.
- **NdB4 on WISH** (time of flight, four banks): `a` is 0.56 % above the published single crystal, where 0.5 % was allowed. Another
  published sample has the refined `a` within 0.03 %.
- **CeO2 round robin:** the size ratio is 0.774, where 0.84 ± 0.05 was allowed.
