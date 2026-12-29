# Instrument, specimen, peak shape and background

The keys of `[instrument]`, `[specimen]` and `[background]`, and the parameters they add.

- [Capillary](#capillary)
- [Flat plate](#flat-plate)
- [Other flat specimens](#other-flat-specimens)
- [Slits and intensity corrections](#slits-and-intensity-corrections)
- [Wavelength](#wavelength)
- [Several emission lines](#several-emission-lines)
- [Peak shape](#peak-shape)
- [Shape of the instrument folded in](#shape-of-the-instrument-folded-in)
- [Numerical profile](#numerical-profile)
- [Asymmetry and axial divergence](#asymmetry-and-axial-divergence)
- [Resolution file](#resolution-file)
- [Background](#background)

The polarization is under [Patterns](data.md#polarization), the banks of times of flight and detectors of energies are
[there](data.md#neutron-time-of-flight) too. Size and strain belong to the [phase](phases.md).

## Capillary

`[specimen.capillary]` with `mu_r = 0.7` corrects the absorption in a capillary. The value is the radius times the packed
powder's absorption coefficient, 0 to 20. Every emission line gets the same value unless it is given
[its own](#several-emission-lines). It appears as `pattern/muR`, fixed: over a limited range of angles the scale and the
displacement parameters imitate it.

`offset = true` adds `pattern/offset_across` and `pattern/offset_along`, how far (mm) the capillary is off the axis at right
angles to the beam, towards the side where 2θ is counted, and along the beam. They move a line by
(across cos 2θ − along sin 2θ) / `radius_mm`. `[specimen.transmission]` and `[specimen.fixed_incidence]` take
`offset = true` too.

## Flat plate

**Displacement.** For a plate that turns with the detector `radius_mm` alone adds `pattern/displacement` (mm), which moves a
line by cos θ. Under a fixed beam and in transmission that law does not hold, and the offsets take its place.

**Transparency and thickness.** `[specimen.plate]` with `mu_per_cm = 50.0` (of the packed powder) and, unless it is opaque,
`thickness_mm = 0.2` adds `pattern/mu` and `pattern/thickness`: the thin plate's loss of intensity at high angles, and with
`radius_mm` under `[instrument]` the transparency. That is a shift and an asymmetric broadening, for which every line is
calculated in layers. A shift alone is wrong by 1 % of the peak height at 100 cm⁻¹, a radius of 217.5 mm and a FWHM of
0.11°, by 19 % at 20 cm⁻¹, and by less than 0.1 % only above some 400 cm⁻¹. The plate must hold the whole beam at the
lowest angle.

**Roughness** is the loss at low angles. Without either key the surface is smooth.

| Key | Parameters | Formula |
|---|---|---|
| `roughness = [0.4, 0.1]` | `pattern/roughness_p`, `pattern/roughness_q` | (p + (1 − p) exp(−q/sin θ)) over its value at θ = 90°, Suortti (1972) |
| `roughness = { c = 0.8, tau = 0.02 }` | `pattern/roughness_c`, `pattern/roughness_tau` | c (τ/sin θ)(1 − τ/sin θ), Pitschke, Hermann and Mattern (1993), whose constant P₀ goes into the scale (times 1 − P₀) and c (divided by it) |

**muR of FullProf.** `mu_r = 0.4` there multiplies the intensities of the plate by the absorption of a capillary,
`pattern/muR`, as FullProf does with `muR`: no property of a plate, but a file from there can have it.

## Other flat specimens

A flat specimen can also be one of these, each the whole absorption of its pattern:

```toml
[specimen.fixed_incidence]                   # opaque, the beam fixed at 5° to the surface
incidence = 5
[specimen.transmission]                      # pattern/mu_t; the scattering vector stays in the plate,
mu_t = 0.5                                   # or with incidence = 80 the beam is fixed at 80° to it
[specimen.film]                              # single phases from the surface down: ZnO/mu_t, Si/mu_t
layers = [{ phase = "ZnO", mu_t = 0.2 }, { phase = "Si", mu_t = 3 }]
```

`mu_t` counts attenuation lengths.

`[specimen.film]` takes both kinds of `roughness` too, `[specimen.fixed_incidence]` that of Suortti, where the mean of
1/sin α and 1/sin(2θ − α), α the angle of the beam to the surface, stands for 1/sin θ. FullProf ignores a roughness with
either, and beside a slit that follows the angle.

## Slits and intensity corrections

These keys of `[instrument]` go with any of the specimens:

| Key | For |
|---|---|
| `variable_slit = true` | a slit that keeps the illuminated length (sin θ) |
| `overflow_below = 20` | a plate shorter than the beam below that 2θ |
| `lorentz = "corrected"` | data already corrected for the Lorentz and polarization factors |
| `lorentz = "in_plane"` | 1/sin 2θ |
| `intensity_curve = { points = [[10, 1], [90, 0.9]] }` | a factor over 2θ, a time (µs) or an energy (keV) |

`intensity_curve` also takes `polynomial = [c₁, c₂, …]` or `maxwellian = [c₁, c₂, c₃, …]`, which is
c₁ + c₂ exp(−c₃/x²)/x⁵ + c₄ exp(−c₅x²) + ….

## Wavelength

`refine_wavelength = true` in `[instrument]` adds `pattern/wavelength`, that of the first line; the others and all widths
change in proportion, f′ and f″ stay. The lines give only the ratio of cell to wavelength, so a refinement that frees both
needs the cell of one phase fixed (a standard), or a second pattern of known wavelength with the same cell or with lengths
that are tied to it, also as sums.

## Several emission lines

These keys stand under the second `[[instrument.line]]` or a later one. The parameters of the third end in 3, and so on.

| Key | Parameters | Meaning |
|---|---|---|
| `own_wavelength = true` | `pattern/wavelength2` | The line keeps its own value while the first is refined, and one that stays fixed holds the cell too. |
| `own_widths = true` | `pattern/U2`, `pattern/V2`, `pattern/W2` | they add to U, V and W for that line |
| `own_ratio = true` | `pattern/ratio2` | the intensity of that line over that of the first; starts from the ratio of the weights and is refined where the peaks of both lines are seen apart |
| `mu_r = 0.4` | `pattern/muR2` | its own absorption in the capillary |
| `mu_t` | `pattern/mu_t2` | its own absorption in a plate in transmission |
| `mu_per_cm = 80.0` | `pattern/mu2` | its own μ₂ in `[specimen.plate]` |

**μ₂ of a plate** sets the transparency of the line, and its intensity times μ/μ₂ (1 − exp(−2μ₂t/sin θ)), t the thickness,
for a line taken up more strongly comes from less powder. The `weight` of the line is then that in the beam. Only the
transparency and the thickness of a thin plate set `pattern/mu2` apart from `pattern/ratio2`; fix one of them where neither
shows.

## Peak shape

The peak shape is that of Thompson, Cox and Hastings, with the axial divergence of `axial`. Another one is taken

- by a whole pattern with `shape = { name = "pearson_vii", m = [2.0, 0, 0] }` under `[instrument]`,
- by one phase with the same under `[[phase]]`,
- by one phase in one pattern with `shapes.<phase> = { … }` under `[[pattern]]`.

The values are starting values of parameters `pattern/m`, or `<phase>/m` for a shape of the phase:

| `name` | keys and their defaults | parameters |
|---|---|---|
| `thompson_cox_hastings`, `gaussian`, `lorentzian` | | |
| `modified_lorentzian`, `intermediate_lorentzian` | (powers 2 and 3/2 of a Lorentzian) | |
| `pseudo_voigt` | `eta = [0.5, 0]` | `eta`, `eta_slope` (per degree 2θ) |
| `pearson_vii` | `m = [2, 0, 0]` | `m`, `m_1`, `m_2`: m + m_1/2θ + m_2/(2θ)², 0.5 to 100 |
| `split_pseudo_voigt` | `eta`, `eta_right = [0.5, 0]`, `wider = [0, 0, 0]` | also `eta_right`, `eta_right_slope`, `wider_U`, `wider_V`, `wider_W` |
| `triple_pseudo_voigt` | `eta`; `satellites` and `offset` have to be given | also `satellite_above`, `satellite_below`, `satellite_offset`: shares of the area at Δλ/λ = ± the offset |
| `numerical` | `angles` (2θ) and `table` have to be given | |

- **Beyond the data.** A rule in 2θ for a shape (`eta_slope`, `m_1`, …) holds within the data; lines beside them keep the
  shape of its end. In the same way the intensities grow with a displacement below zero up to the end of the data and no
  further.
- **Lorentzian share.** That of the pseudo-Voigt shapes is refined between 0 and 1 first, and past that only from the
  minimum found there: far outside, the fit has false minima. A share that ends outside is named in a warning. The shares of
  a split sample stay between 0 and 1.
- **Times of flight and energies.** On a bank whose `pulse` is `symmetric` and over energies the same names go with d (Å) or
  E (keV) in place of 2θ: `eta_slope`, `m_1`, `m_2` and `angles`; and `wider_U`, `wider_V`, `wider_W`, and U, V, W of a
  side, with d⁴, d², 1 or E², E, 1. Beside the rise and decay of a pulse a shape is refused. Asymmetry, axial divergence and
  the triple shape are for angles only.

## Shape of the instrument folded in

`instrument` folds the shape of the sample with a fixed one of the instrument, and the widths in `pattern/U` to `pattern/Y`
are then those of the sample. One of the two is split, the other the same on both sides:

```toml
shape = { name = "split_pseudo_voigt", instrument = { U = 1e-3, V = -1e-3, W = 1e-3, X = 0.01, Y = 0 } }
# or
[instrument.shape]
name = "thompson_cox_hastings"
[instrument.shape.instrument]
left  = { U = 1e-3, V = -1e-3, W = 2e-3, eta = 0.6, eta_slope = 0 }
right = { U = 1e-3, V = -1e-3, W = 1e-3, eta = 0.2, eta_slope = 0 }
```

- The numbers have the units of `pattern/U` to `pattern/Y`: U, V and W give a variance (deg²), not the square of a FWHM.
- Every key but `W`, and `eta` of a side, may be left out.
- Each side is taken apart into its Gaussian and its Lorentzian width (Thompson, Cox and Hastings 1987), of which the
  squares and the widths themselves add up. That is within 1 % of the peak height of a true convolution for a peak alike on
  both sides, and less exact the more they differ.
- On a symmetric bank or over energies, the `instrument` of a split shape is given by `sigma0` to `gamma2`, with the units
  of the widths of the pattern.

## Numerical profile

Each entry of the `table` of a numerical profile is a distance from the peak, in FWHM, and the height there at each of the
`angles`: `angles = [30, 90], table = [[-3, 0, 0], …, [0, 1, 0.98], …, [3, 0, 0]]`. The heights are brought to unit area, and
interpolated linearly between two angles. FullProf has the same in its `.shp` files, with a slope after each height, which is
left out here.

## Asymmetry and axial divergence

**Asymmetry.** All shapes but the split one take `asymmetry = [-0.05, 0, 0, 0]`, the parameters `asymmetry_1` to
`asymmetry_4` (Bérar and Baldinozzi 1993; the first is negative for a tail towards low angles), which act below
`asymmetry_below` (degrees 2θ, 180 without it).

**Axial divergence.** `axial` goes with `thompson_cox_hastings` and `pseudo_voigt` (FullProf's peak shapes 7 and 12), with or
without `asymmetry`, or with no `shape`. It acts on the phases that have no shape of their own and on those whose own
`thompson_cox_hastings` or `pseudo_voigt` has `axial = true`, so that phases with one divergence may differ in η. It is an
error if no phase takes it.

**Of one phase.** A phase whose shape has `axial = [0.02, 0.01]` has a divergence of its own, S/L and H/L in the parameters
`<phase>/S_L` and `<phase>/H_L`, with or without one of the pattern.

**Both together.** The asymmetry multiplies the axial profile, whose area then is not exactly 1. `axial` and `asymmetry_1`
describe nearly the same tail, so refine both only with sharp low-angle peaks.

## Resolution file

`resolution = { file = "instrument.irf", res = 1 }` under `[instrument]` adds the widths of a resolution file to those of the
sample. `bank` counts from 0, and `wavelengths = [λ1, λ2]` says which lines two sets of constants are for.

With `time_of_flight` the file is one with `res = 5` (`back_to_back`, `ikeda_carpenter`, `symmetric` without rates) or
`res = 6` (`crossover`):

- Its constants add to the parameters of the same meaning (SIGMA to sigma2, sigma1, sigma0, GAMMA to gamma2, gamma1,
  gamma0, ALFBE and ALFBT to the rates). Its lists of widths, rates and shifts are linear in d between their points and
  constant beyond.
- sigma1 and the rates that the file gives start at 0 then and stand for what the sample adds. In a project that has them
  already, set them to 0 after `load_resolution`. A beta0 or kappa of `ikeda_carpenter` that is 0 in the file is none.
- The pattern keeps its own zero, difC, difA, difB and 2θ, and a fit that holds others than the file says so.
- `calibration = true` beside `res` takes those of the file, unless `[parameters]` gives one, and `two_theta` and `dif_c` of
  the bank may then be left out. In a project `take_calibration` does, which names what it replaces and leaves refined
  values alone unless it is told to take them too.

## Background

`[background]`, or `[pattern.background]` with several patterns, comes on top of the polynomial of `background_terms`:

| Key | What it adds |
|---|---|
| `points = [[2θ, height], …]` | points joined by `interpolation = "linear"` or `"spline"` |
| `find_points = 15` | points found in the data |
| `file` | a measured background |
| `distances = [1.6]` | the Debye scattering of an amorphous part (Å) |
| `peaks = [{ position = 40, area = 500, fwhm = 8, eta = 0.5 }]` | broad pseudo-Voigt peaks |
| `inverse = { at = 10, terms = 3 }` | b₁ (10/2θ) + b₂ (10/2θ)² + b₃ (10/2θ)³, for a background that rises towards the beam |
| `filter = 400` | takes from what the fit leaves all waves longer than that many points |
| `least = 0` | keeps the background of a fit at this value or above at every point, whatever its parts |
| `held = 3` | leaves its refined parameters where they start for the first three iterations |

- **Points found in the data** stand in the place of `points`, with `background_terms` at 0.
  `find_points = { points = 30, threshold = 0.05 }` takes those that stand above their neighbours by up to 5 % of the height
  of the pattern instead of 2 %; the more it is, the more of a peak may pass for background.
- **Debye scattering** works over times of flight and energies too, with Q from the calibration of the bank as it is refined.
  Over angles Q follows the zero shift and a refined wavelength, but not a displacement of the specimen.
- **Peaks** take `[low, high]` for a FWHM or η that differs between the sides. Their parameters are
  `pattern/background/position1`, `area1`, `fwhm1` and `eta1` (`fwhm_left1`, `fwhm_right1`, …), and so on for each peak.
- **Inverse terms.** `pattern/background/inverse1`, … are the heights of the terms at 2θ = `at`, and 1 there gives the B₁ to
  B₃ of FullProf's background −3.
- **Filter.** A converted `.pcr` has no less than a sixth of the points of the pattern there, as in fp2k.
- **Least.** A warning says where the background rests at this value. With `filter` the filtered background is cut off at it.
- **Held** lasts that many iterations of a fit, or until the others have converged, so that a flexible background does not
  take what belongs to peaks that are not yet in place.
