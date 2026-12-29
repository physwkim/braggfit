# Patterns and other data

What a refinement can be fitted to, and how the input file says so. The [guide](../guide.md) shows how to load a pattern
in the window.

- [The data block](#the-data-block)
- [File formats](#file-formats)
- [Files that do not say their layout](#files-that-do-not-say-their-layout)
- [Weighting](#weighting)
- [Leaving out regions and reflections](#leaving-out-regions-and-reflections)
- [Polarization](#polarization)
- [Several patterns together](#several-patterns-together)
- [Neutrons](#neutrons)
- [Neutron time of flight](#neutron-time-of-flight)
- [Energy-dispersive X-rays](#energy-dispersive-x-rays)
- [A refinable spectrum](#a-refinable-spectrum)
- [Pair distribution functions](#pair-distribution-functions)
- [Change the kind of data in a project](#change-the-kind-of-data-in-a-project)

## The data block

`sampling` under `[data]` is required:

| Value | Meaning |
|---|---|
| `"point"` | a step scan |
| `{ bin_width = 0.010 }` | a histogram such as mythen-reduce writes; the model is averaged over each bin |

A bin width above the step of the data is refused, one below it brings a warning.

Rebin mythen-reduce data to 0.010° before refining. At 0.003° neighbouring bins of a merged 4B pattern correlate by 0.4 and
the esds are too small by a factor of about 1.3; at 0.010° the correlation is 0.07.

## File formats

`file` may be plain columns, or a file as a diffractometer or a program left it. The format is told by what stands in the
file:

| Files | From |
|---|---|
| `.fxye`, `.gsa`, `.raw` | GSAS, constant steps of 2θ, angles in hundredths of a degree |
| `.xrdml`, `.udf`, `.csv` | PANalytical |
| `.uxd` | Bruker |
| `.ras` | Rigaku |
| `.cpi` | Sietronics |
| `.chi` | Fit2D |
| `GENERAL` and `IGOR` files | RIETAN |
| first angle, step and last angle, then the counts | |
| the profile in a powder CIF | |
| two or three columns under lines of titles | |
| HDF5 with an NXazint1d entry | MAX IV's azint |

Scans of one file over different angles are put together by their counting times. What was put together, multiplied in or
left out is said under the pattern.

**HDF5 with NXazint1d.** The entry may stand on its own or beside the 2D data.

- `frame = 3` picks one of several frames.
- The axis may be 2θ or q.
- The wavelength is taken from the monochromator and can be left out under `[instrument]`; the rounded energy is not used.
- Bins without a value are left out.
- Without `I_errors` the `weighting` has to be given: normalised intensities are not counts.
- What else the file says, such as a monitor that was not applied, is printed.
- Every number in the entry with one value for each frame, such as the temperature of the sample, goes with the frame into
  the results of `braggfit sequence`.

## Files that do not say their layout

A file of several banks, or one that does not say how it is laid out, is given its layout with `--as` in the commands
`braggfit pattern`, `as` in `[data]` and in `load_data`, and "read as" beside "Load data…" in the window. This goes for
angles, times, energies and G(r).

| Option | Meaning |
|---|---|
| `--as fullprof:3` | FullProf's number of the format (`Ins`) |
| `fullprof:14,2` | the second bank of it |
| `gsas-times:2` | a bank of GSAS by time of flight |
| `columns:1,3` | the third of many columns; a third number is the column of the uncertainties |

```toml
[data]
file = "banks.gss"
as = "fullprof:14,2"               # the second bank; or "gsas-times:2", "columns:1,3"
```

Example: `braggfit pattern adjust many.dat --as columns:1,3 --factor 2 --out third.xye`.

The banks of time, intensity and σ of ISIS are format 14 of FullProf. Their intensities are taken times 1000 unless a line
`# fac_y` says otherwise.

## Weighting

`weighting` under `[data]`:

| Value | Meaning |
|---|---|
| `"sqrt"` | raw counts without a third column |
| `"unit"` | the same weight for every point |
| `"likelihood"` | weights from the calculated pattern; the fit is repeated until they agree |

`"likelihood"` finds the maximum of the likelihood of counts: √y pulls a fit of few counts per point below the data. It also
accepts data with a σ column, whose σ²/y is taken as the size of one count. The output then has the deviance.

## Leaving out regions and reflections

- `excluded = [[20.0, 21.5], [35.2, 35.6]]` under `[data]` leaves out the points of these 2θ regions, both limits included.
  They stay in the project, count nowhere, and come back when the region is taken out.
- `smallest_d = 1.5` under `[data]` leaves the reflections with a spacing below 1.5 Å out of this pattern, and
  `smallest_d = { name = 2.14 }` only those of that phase, satellites included. The cell given for the phase decides, so
  that none comes or goes while the cell is refined. In the project it is the correction `smallest_spacing`.
- A reflection beside an excluded region or an end of the data counts in the R values of its phase by the share of its
  profile that was measured. `least_measured = 0.95` in `[data]` leaves those with a smaller share out of them and out of
  the lists of reflections, those of a Le Bail fit included, while the fit keeps them.

## Polarization

`polarization` under `[instrument]` is 0.5 for an unpolarized tube without a monochromator, or
`{ monochromator = 26.6, mosaic = 1.0 }` for a crystal at that 2θ in the beam of such a tube.

With a crystal monochromator at 2θ_M, before or behind the specimen, a tube's light has

p = m/(1 + cos²2θ_M) + (1 − m)/(1 + |cos 2θ_M|),

with m the share that reflects as a mosaic crystal: 1 if not given, 0 for a perfect one.

**Window:** the same under New…, and as "monochromator 2θ" of a pattern. **AI client:** `set_model` takes it as the
polarization of `x_ray`.

## Several patterns together

Several patterns refine together with a `[[pattern]]` for each in place of `[data]` and `[instrument]`:

```toml
[[pattern]]
name = "n"
weight = 1.0                       # on top of the esds of the data
background_terms = 6
[pattern.data]
file = "neutrons.xye"
sampling = "point"
[pattern.instrument]
wavelength = 1.909
radiation = "neutron"              # constant wavelength; X-rays without this line
```

- They share the structure and cell of every `[[phase]]`. Instrument, zero, background, terms and scales belong to each
  pattern, as `n/zero` and `n/PbSO4/scale`.
- An entry `"n/PbSO4/a"` in `[parameters]` gives the pattern its own value, which can be free, fixed or tied to the shared
  one: `{ tie = "0.999 * {PbSO4/a}" }`.
- `patterns = ["n"]` under a `[[phase]]` leaves it out of the others, as for a phase that only one temperature or one sample
  has.
- The esds of unequally weighted patterns stay those of the data.
- `braggfit lebail` leaves out the lists of intensities and G(r), which have no lines to take intensities from: a note says so,
  and what only they have keeps its value.

## Neutrons

Neutron scattering lengths come from [periodictable](../../THIRD-PARTY-NOTICES.md). `lengths = { Li1 = -2.22 }` under
`[[phase]]` sets them by atom (fm), and `Gd1 = [6.5, -13.82]` gives an absorber its imaginary part too, with either sign,
for one wavelength.

- Nuclei with a resonance near thermal energies (Sm, Eu, Gd, Cd and some isotopes) are refused without one, except in a
  Le Bail fit.
- Elements whose published lengths disagree are named in a note with the value and its source.
- Only the absorption by μR or μ that the input gives is corrected.

## Neutron time of flight

A bank of a neutron time-of-flight instrument has times (µs) in place of angles and a calibration in place of a
wavelength. Several banks are several `[[pattern]]`. The time in µs is the axis everywhere: excluded regions, bin width,
nodes of the background, plots and exports.

```toml
[data]
file = "bank.dat"                  # time, intensity per µs, esd; points of zeros at the ends are left out
sampling = { relative_bin_width = 0.00064 }   # Δt/t; or { bin_width = 5.0 } in µs
min = 16600
max = 93000
[instrument]
radiation = "neutron"
[instrument.time_of_flight]
two_theta = 152.9
dif_c = 20752.1                    # µs/Å
pulse = "back_to_back"             # or "ikeda_carpenter", "crossover", "symmetric"
spectrum = { file = "vanadium.dat" }          # of data not divided by it; or { range = […], coefficients = […] }
curve = { range = [16000, 94000], terms = 3 } # a refinable factor of it, or all of it without one
absorption = { cylinder = { mu_r = 0.0, per_angstrom = 0.16 } }   # or plate, exponential
```

### Calibration and peak shape

All of these are parameters under `pattern/`.

| Quantity | Formula |
|---|---|
| time | zero + difC d + difA d² + difB/d |
| Gaussian variance | sigma0 + sigma1 d² + sigma2 d⁴ + sigma_over_d2/d² + sigma_times_d d |
| Lorentzian FWHM | gamma0 + gamma1 d + gamma2 d² |
| rise of the pulse, back to back | alpha0 + alpha1/d + alphaQ/√d |
| fall of the pulse, back to back | beta0 + beta1/d⁴ + betaQ/d² |

- `ikeda_carpenter` has the alpha0, alpha1, beta0 and kappa of Ikeda and Carpenter.
- `crossover` has a second set for epithermal neutrons, whose names end in `_e`.
- `symmetric` has neither rise nor fall (Npr = 7), for long pulses.
- The sigmaQ of files before version 31 is sigma_over_d2.

Start with sigma1 and the rates near those of the instrument: a peak below a third of a bin is refused. An `.instprm` file
of GSAS-II for times of flight is not read.

### Absorption

A in the exponentials is the parameter `pattern/absorption`.

| `absorption` | Correction |
|---|---|
| `{ cylinder = { mu_r, per_angstrom } }` | a cylinder; takes a fixed `smallest = 0.01`, the transmission wherever it would be less |
| `{ exponential = { coefficient } }` | exp(−Aλ²) |
| `{ exponential_linear = { coefficient } }` | exp(−Aλ) |
| `{ plate_backwards = { mu_t, per_angstrom } }` | (1 − exp(−2μt))/2μt at any angle of the bank |
| `{ annulus = { mu_r, per_angstrom, inner } }` | a hollow cylinder whose inner radius is `inner` times the outer one R of μR |

**Hollow cylinder.** `pattern/inner` can be refined where the drawing of the holder is not to be trusted. The absorption and
the displacement parameters imitate it, so fix those first.

**Walls of the holder.** `annulus` takes them as `wall = { thickness, mu_r, per_angstrom }`, all three by the same R: one
wall around the specimen and one within the hollow, or only the outer one with an `inner` of 0, a solid specimen in a can.
They are fixed, and only their absorption is calculated: what the holder scatters belongs into a phase or an excluded
region.

## Energy-dispersive X-rays

White X-rays with a detector that measures energies at a fixed angle have energies (keV) in place of angles
(`load_energies` in a project):

```toml
[data]
file = "energies.dat"              # energy, counts, esd
sampling = { bin_width = 0.02 }    # keV
[instrument]
radiation = "xray"                 # without a polarization, which is part of the scale at one angle
[instrument.energy_dispersive]
two_theta = 14.0
spectrum = "beam.dat"              # keV, photons per keV that the detector would count of the beam
curve = { range = [10, 62], terms = 4 }   # a refinable factor of it, or all of it without a table
absorption = { shape = "cylinder", size_mm = 0.25, coefficients = [[10, 12.1], [13.04, 5.9], [13.04, 14.2], [60, 0.3]] }
```

All of these are parameters under `pattern/`:

| Quantity | Formula |
|---|---|
| channel | zero + gain E + gain2 E², with E = hc/(2 d sin θ) |
| Gaussian variance | sigma0 + sigma1 E + sigma2 E² |
| Lorentzian FWHM | gamma0 + gamma1 E |

- The gain and the cell determine only their ratio, so one of them stays fixed.
- The absorption coefficients are keV and 1/mm, an edge as the same energy twice.
- `size_mm` is the radius of a cylinder (`pattern/radius`) or the thickness of a plate (`pattern/thickness`).
- With `anomalous = "table"` every reflection has the f′ and f″ of its own energy; within 0.2 % of an edge they cannot be
  trusted.

## A refinable spectrum

`curve` is exp(Σ cᵢ Tᵢ), Chebyshev polynomials over a range that holds the data, 1 to 8 of them; the cᵢ are
`pattern/spectrum/1` and so on. That of a bank of times of flight is the same with its range in µs; FullProf has only a
fixed spectrum there.

A smooth spectrum and the displacement parameters look alike, exactly so from two terms on, and it can take up the
intensities that a wrong position leaves. So refine it on a phase of known structure with the positions and displacements
fixed, then fix it. Refined with those of the only phase, it gives a warning.

## Pair distribution functions

A pair distribution function G(r) in 1/Å² over r in Å, reduced from a total-scattering measurement elsewhere, is a kind of
data too (`load_pairs` in a project). It is fitted by itself or beside patterns that share its phases:

```toml
[data]
file = "nacl.gr"                   # r, G and, if known, its esd
min = 1.5
max = 20.0
[data.pair_distribution]
qmax = 25.0                        # 1/Å: G(r) is cut off as the measurement was
within = 3.0                       # Å: nearer pairs have widths of their own, `<phase>/ratio`
diameters = { NaCl = 50 }          # Å: phases that are spheres, `<phase>/diameter`
```

### Size and shape of the particles

- `diameters = { NaCl = { mean = 50, degree = 4 } }` is for spheres of many sizes: the diameters d are distributed over the
  atoms as dⁿ exp(-d (n + 1)/mean), n the degree from 3 to 100, with the variance mean²/(n + 1).
- `thicknesses = { clay = 20 }` is for phases that are sheets of this thickness in Å, many times as long and wide,
  `<phase>/thickness`. FullProf's description of G(r) has their formula, its MolPDF no keyword for them.

### Molecules

Narrow peaks can go with the molecule in place of the distance:

- `molecules = { urea = "all" }` takes all atoms where the phase lists them as one molecule.
- `{ urea = [["C1", "O1", "N1 -x,-y,z"]] }` names the atoms of each; two atoms will do for a single bond. The space group
  makes the other molecules.

Pairs within a molecule and those nearer than `within` share the ratio. With `exponential = true` they have
1 - exp(-s r) times the usual width instead, s being `<phase>/sharpening` in 1/Å.

### Widths and weights

- The peaks are as wide as the displacement parameters of the two atoms, narrowed by `<phase>/delta1` and `/delta2` for near
  pairs that move together. `pattern/qdamp` and `pattern/qbroad` are the resolution of the instrument.
- The radiation gives the weights of the pairs. Neutron weights are the scattering lengths and X-ray weights the form
  factors at Q = 0 without f′. There is neither a wavelength, a polarization nor a background.
- As is usual, a peak is a Gaussian at the mean distance, as wide as the motion along the pair. Motion across it, which
  moves and skews the true peak, counts only as if it were the same as along it, so strongly anisotropic atoms bias the
  cell: by up to 0.00004 Å for a perovskite, by 0.0006 Å in c of 4.6 Å for layers whose U33 is four times U11 (exact G(r),
  1.5 to 20 Å).
- The points of a G(r) are not independent, so its esds are too small when it is finer than π/Qmax.

Refused with G(r) are corrections, magnetic and modulated structures, spread atoms, faults, electrons, bins, Le Bail and
density maps. Its scales give no weight fractions.

### Which pairs make a peak

`braggfit pairs nacl.json --reach 5 --out pairs.txt` tells which pairs a peak is made of: their distance, the two atoms, how
many the cell has, the area of the peak in the radial distribution function and its width, with the factor on it for near
pairs. **Window:** Reflections under Tools, with the distance as a field. **AI client:** over MCP `pairs` or `export`.

## Change the kind of data in a project

| To | Window | AI client: `load_data` with |
|---|---|---|
| times of flight | "Load times of flight…" in the step Data | `time_of_flight` |
| energies | "Load energies…" | `energy_dispersive`, which needs only the angle of the detector |
| a list of integrated intensities | "Load a list of intensities…" | `intensity_list` |
| G(r) | "Load G(r)…" | `pair_distribution` |
| angles again | "Load data…" | no such word |

- **From angles to times or energies.** It takes one step, with the file and its detector bank. The phases with their
  parameters stay except their scales; the radiation, instrument, background and excluded regions start anew.
- **Times.** The bank is then the correction `time_of_flight`, which also holds the shape of the peaks. Another `two_theta`
  in it leaves the calibration and the other values of the bank as they are.
- **Energies.** The axis is in keV. The spectrum of the beam and the absorption of the specimen are then set in the
  correction `energy_dispersive`.
- **List of intensities.** Its axis is the place in the list, from 1. See [single crystals](single-crystals.md).
- **G(r).** A new refinement starts from one too, if its name ends in `.gr` or it has the settings of PDFgetX before its
  points. Both take Qmax, qdamp and qbroad from these, a new refinement the radiation too.
