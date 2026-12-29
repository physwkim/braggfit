# Results: agreement, reflections, density maps

What a fit gives beside its parameters, how to list the reflections for other programs, and Fourier maps.

- [R values](#r-values)
- [Correlations](#correlations)
- [List of reflections](#list-of-reflections)
- [Reflections for other programs](#reflections-for-other-programs)
- [Merged list of a crystal](#merged-list-of-a-crystal)
- [Overlapping intensities](#overlapping-intensities)
- [Density maps](#density-maps)
- [Resonance at an absorption edge](#resonance-at-an-absorption-edge)

What the result says of moments is under [magnetism](magnetism.md#what-the-result-says), weight fractions under
[phases](phases.md#weight-fractions), CIF files and reports under [structure files and pictures](structure-files.md).

## R values

Result and `get_result` have the Bragg R of each phase, the unweighted misfit of its reflection intensities where the data of
overlapping lines are shared as the model has them; there is none for Le Bail. Beside it stand

- the same of F,
- those of the nuclear and of the magnetic reflections,
- that of the magnetic ones without a nuclear one at their place,
- the share of the phase in the observed intensity.

The reflection list tells by `magnetic` and `mixed` which is which. A list of intensities has R(F²), wR(F²) and R(F) for its
nuclear, magnetic and mixed observations instead.

"More statistics" in the window and `statistics` of `get_result` have

- R values without background and of the points that a reflection reaches,
- Durbin-Watson d with the range that noise allows,
- for counts the deviance with the Akaike and Schwarz criteria (the latter with ln n of the n points),
- the effective number of reflections, where those that overlap count as one.

## Correlations

`braggfit correlations lab6.h5 --above 0.5` lists the pairs of refined parameters that go together, `--matrix` the whole matrix.
**Window:** "Correlations" of the Result and Export. **AI client:** over MCP it is `correlations`.

## List of reflections

`braggfit reflections lab6.h5 --out lab6.cif` lists the reflections of every phase in the range of the data (those centred
outside, which a Le Bail fit takes along, are left out) with d, position, width, |F|² observed and calculated and the real and
imaginary part of F; as a table, or as a CIF by the name of the file.

- **Observed values** are Rietveld's partition of the data by the model. Their esd comes from the σ of the data alone, with the
  model, its background and the shares taken as exact, so it is too small where reflections overlap; there is none for data
  without σ that are weighted equally. A phase of a Le Bail fit has observed values only, |F|² up to its scale.
- **Size and strain.** The size λ/(β cos θ) and the strain β/(4 tan θ) come from the integral breadths β that the size and
  strain models give this reflection, or X/cos θ and U, Y once a resolution file has the widths of the instrument (V and W
  must be 0 then).
- **Widths.** The last columns are the FWHM of the Gaussian and the Lorentzian part of every peak, of its low and its high side,
  as the `.wid` file of FullProf's Pawley program has them.

**Window:** Export ▸ Reflections, and Tools ▸ Reflections shows them on the screen: a click on one leads to its place in the
curves. **AI client:** over MCP it is `reflections`.

## Reflections for other programs

The ending after `--out` picks the format of `braggfit reflections`:

| Ending | For |
|---|---|
| `.mstf` | magnetic structure factors |
| `.int` | a list of integrated intensities ([merged](#merged-list-of-a-crystal) or [overlapping](#overlapping-intensities)) |
| `.inflip`, `.edma` | Superflip and EDMA |
| `.hkl`, `.ins` | SHELXS |
| `.sir` | SIR97 |
| `.cdr`, `.pow` | XLENS |

None of these files was opened in the program it is for. Those of Superflip and EDMA are read back in the tests by the manuals
of the programs.

**Magnetic structure factors.** `--out lab6.mstf` writes the reflections from moments with their magnetic structure factor
∫ M(r) exp(2πi q·r) dr of one cell and the magnetic interaction vector, its part across q, both complex in μB along unit vectors
parallel to a, b and c; those of a modulated structure have none here. In the list of a crystal every magnetic domain has a line
of its own, with its number and share at the end.

**Superflip and EDMA.** `--out lab6.inflip` writes the observed |F|² as an input of Superflip, which finds a density by charge
flipping and needs no phases, so it suits a Le Bail fit; `--out lab6.edma` one of EDMA, which looks for the atoms in the result.
The atoms of the phase, where it has any, give the composition. `--phase` chooses among several, and moments are left out.

**SHELXS.** `--out lab6.hkl` and `--out lab6.ins` write |F|² with its esd (`HKLF 4`, on a scale of its own) and the crystal as
SHELXS reads them, with `TREF` for direct methods; from a powder pattern without the reflections that have less than half of
their profile in the data, or from the merged list of a crystal. What is in the cell comes from the atoms, or without any from
the formula and Z of the CIF; for neutrons every scattering length stands in its own `SFAC`, with an absorption cross-section
of 0. A lattice that `LATT` does not have and inversion centres of which none is at the origin are refused.

**SIR97.** `--out lab6.sir` writes the crystal; the program reads the reflections of `lab6.hkl` beside it. The file follows the
public pages and examples of the SIR programs. The group goes by its symbol, as before 1992, so it has to be a setting of the
tables, a monoclinic one with the axis b. Data of neutrons or electrons are marked by a word that the manual of Sir2019 has; the
older programs may not know it, and lengths of your own are not passed on.

**XLENS.** `--out lab6.cdr` and `--out lab6.pow` write the crystal and the intensities of a pattern by angle for XLENS, direct
methods for powders, by its manual. Reflections that overlap, as in the .int file, are one group: the first has NGRUP 1 and the
others 0, and all have the square root of the group's Σ m|F|², on a scale of its own. The strongest scatterer comes first, with
−1 for deuterium and −5 for boron 11 in neutron data. FullProf (Jvi = 12) writes another .pow: the sum without the root, groups
numbered 1, 2, 2, 3 … and no width. `--fullprof-pow` writes that one, for those who have fed XLENS with it, on a scale of its own
too.

## Merged list of a crystal

Of a list of integrated intensities of a crystal `braggfit reflections` gives the means over equivalent reflections instead, as a
table or with `--out merged.int` as a list to load again: by the magnetic group for satellites and wherever moments add to the
main reflections, by the space group else.

- Mates h k l and −h −k −l are merged for satellites, and for main reflections where the group has the inversion.
- What the model forbids is left out and counted, with its mean I/σ.
- Reflections of a modulated phase, sums of reflections and flipping ratios are not merged.

**Window:** Export ▸ Merged reflections. To merge a list without a model see [single crystals](single-crystals.md#merge-a-list).

## Overlapping intensities

Of a phase of a Le Bail fit `--out lab6.int` writes a list of the powder: reflections nearer to the next one than 0.7 of their
mean width in one sum, with the esd that the fit gives the sum, from the lowest angle up. It is the `_cltr.int` of FullProf
(Jvi = 11), which its annealing and `intensities` of `[search]` read. Sums that another phase shares are left out, and satellites
are refused. Patterns by time of flight or energy get a wavelength that puts the last reflection at 60°.

**Window:** Export ▸ Overlapping intensities.

## Density maps

`braggfit density lab6.h5` lists the peaks and holes of the difference map Fo − Fc of a phase, with the height, the height over
the rms of the map and the nearest atom. The last column of the list has the other peaks within 3.5 Å, at most six, as their
number in the list and the distance. The unit is e/Å³ with X-rays and fm/Å³ with neutrons.

**Window:** "Density" of the Result and Export ▸ Density. **AI client:** `density`, and `export` with `section` for a plane.

### Which map

| `--map` | Coefficients |
|---|---|
| (none) | Fo − Fc |
| `observed` | Fo |
| `calculated` | Fc |
| `double` | 2Fo − Fc |
| `patterson`, `patterson_calculated` | Fo² or Fc²; its peaks are the vectors between the atoms, with their length and the pair nearest to them; F(000)² is left out |

The phases and, where reflections overlap, the shares come from the model, so a peak is a hint to test by a refinement.

- The intensities of a Le Bail fit get the phases, and the scale, of the atoms that its phase has; without atoms there is only
  the Patterson map, in units of its own, as for a phase from a list of strengths or amplitudes.
- A list of single-crystal intensities gives maps too: an observation of several reflections is shared out among them as the
  model has it.

### Reflections and grid

| Option | Meaning |
|---|---|
| `--d-min`, `--step` | the reflections and the grid (Å) |
| `--d-max 4` | leaves out reflections of a larger d |
| `--sigmas 3` | leaves out those whose \|F\| is less than 3 of its esds, which the data have to have |
| `--phase`, `--pattern` | choose among several |

Over MCP the two in the middle are `d_max` and `sigmas` of the `map`, in the window fields beside the kind of map.

### Coefficients or a map of your own

**Coefficients.** `--from own.txt` maps coefficients of your own in the cell of the phase, a line `h k l A B` for each reflection
with F = A + iB, or as `--columns "h k l Fo Fc phase - sigma"` names them (phase in degrees, `-` for a column that is not used),
and then `--map` says what is summed. `--f000 118` adds F(000) and `--scale 0.5` multiplies all of them. The unique reflections
are enough; a list that does not have the symmetry of the group, as after a shift of the origin, is refused.

**A map.** `--from entropy.pgrid` reads a map itself, as one of maximum entropy: `.pgrid` and `.ggrid` of VESTA and Dysnomia,
`.grd`, or `.ccp4`, `.map`, `.mrc` of one whole cell. Its peaks get the nearest atoms, and planes and files are made of it as of
any other map; the cell must be that of the phase within 0.1 %, and the group is checked as above. Only `--scale` goes with it.

**Window:** both are "Map from a file…". **AI client:** over MCP both are `from` of the `map`.

### Files of a map

| `--out` | Content |
|---|---|
| `map.ccp4`, `.map`, `.mrc` | one cell of the map as MRC2014, the format of CCP4 |
| `map.grd` | text for VESTA, which does not read the other |
| `peaks.txt` | the list, as in `--out peaks.txt` |
| `lab6.mem`, `lab6.prf` | Dysnomia, see below |
| `lab6.fou`, `lab6.inp` | GFourier and Fourier, see below |

**Dysnomia.** `--map observed --out lab6.mem` writes the observed structure factors, with their esds, for a density of maximum
entropy by Dysnomia, and `--out lab6.prf` the settings for it; `--map difference` those of the difference. All of the cell is
written, in P1. The data need σ. Both follow the manual of Dysnomia and are read back by it in the tests; neither was opened in it.

**GFourier and Fourier.** `--out lab6.fou` writes the coefficients of any of the maps, that of a moment too, and `--out lab6.inp`
the input with which GFourier and Fourier of the FullProf suite draw it, also in P1. These programs count h and −h as one term,
so the input asks for half of F(000) and twice the sum.

### Planes

`--plane 1,-1,0 --height 0.5` cuts the map along a lattice plane, there where hx + ky + lz = 0.5 (0 without `--height`).
`--out plane.png` (or `.bmp`, `.svg`, `.eps`, `.ps`) draws one cell of it with contour lines, `--contour` rms apart, and the atoms
within 0.5 Å; `--out plane.txt` writes the values at its points.

### Moment density

`--moment` maps the magnetic moment in μB/Å³ in place of the nuclei, along `--along u,v,w` or the direction of the largest
moment.

- Neutrons see only the part of the moment across the scattering vector; the part along it is taken from the model.
- Moments that repeat after several cells have a map of all of them, up to 12 along an axis, and x, y, z and the planes are then
  of that larger cell; a wave that does not repeat has none.
- Flipping ratios give this map and not that of the nuclei: each ratio is solved for the amplitude, and of its two solutions the
  one nearer to the model and to the equivalents is taken.

**Window:** "of the moment along" under Density. **AI client:** over MCP they are `moment` and `along` of the `map`.

## Resonance at an absorption edge

`braggfit anomalous-difference joint.h5 --pattern edge --reference far --out difference.txt` says what resonant scattering changes
in a pattern near an absorption edge, from a joint fit with a second X-ray pattern away from it.

- `without_resonance` is the pattern with the f′ and f″ that the model has in the second, and both the data and the model less it
  are written.
- The `reduced` columns need no model for the second: from the data of both, and from both calculated patterns, the background
  and the Lorentz-polarization factor are taken off, the first is scaled to the same integral over the common 1/d, and the second
  is subtracted, interpolated to the same 1/d; the esd is that of the counts of both, with the scale taken as exact.
- Peaks of unlike widths leave a wave at the place of each.
- Other wavelengths of a line are left in, so it is meant for monochromatic data.

**Window:** Export ▸ Resonance in … against …. **AI client:** over MCP it is `export` of `anomalous_difference`.
