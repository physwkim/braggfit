# Integrated intensities and single crystals

Lists of intensities, of a single crystal or a powder, take the place of a pattern, alone or beside patterns. This page
also has the tools for data of a crystal before a refinement.

- [Input](#input)
- [Weights](#weights)
- [Formats](#formats)
- [Twins](#twins)
- [Magnetic domains](#magnetic-domains)
- [Flipping ratios](#flipping-ratios)
- [Extinction and half the wavelength](#extinction-and-half-the-wavelength)
- [Merge a list](#merge-a-list)
- [Planes of the reciprocal lattice](#planes-of-the-reciprocal-lattice)
- [Find twin laws](#find-twin-laws)

## Input

```toml
[data]                               # or [pattern.data]; no sampling
file = "crystal.hkl"
weighting = { shelx = { a = 0.05, b = 0.2 } }   # w = 1 / (σ² + (aP)² + bP), P = (max(I, 0) + 2 I_calc) / 3
excluded = [[17, 17]]                # like min and max, places in the list, from 1
[data.intensities]
format = "hklf4"                     # "hklf3", "hklf5", "fullprof", "white", or "columns": h k l I σ
twins = [[[0, 1, 0], [1, 0, 0], [0, 0, -1]]]    # turns h k l into those of domain 2, 3, …
# kind = "powder"                    # with the multiplicity and Lorentz factor of a powder; "crystal" without it
# phase = "PbSO4"                    # needed with several phases
# half_wavelength = true             # adds pattern/half_wavelength, the share of λ/2; for a crystal, white beams and ratios too
# domain_scales = true               # a scale for each domain, <phase>/scale2, …3, instead of shares
# flipping = { field = [0, 0, 1], polarization = 0.95, flipper = 0.98 }   # the values are flipping ratios
# min_over_sigma = 3                 # leaves out what is below 3 σ, or a value by phase
# weights = { NiO = 4 }               # multiplies the weights of the intensities of this phase
# partial = 1                        # adds the partial structure factors of a FullProf file, times this; for ratios see below
# transmission = true                # multiplies the calculated values by the absorption column of a "white" file
```

- The output has R(F²), wR(F²) and R(F) of each list.
- The wavelength is that of the file unless `[instrument]` has one.
- X-ray intensities of a crystal are taken as corrected for polarization.
- μR and the polarization of a FullProf powder list are used, and are not to be given a second time.
- A σ of 0 is none: a list without any takes `weighting = "unit"`, and where others have one the reflection is left out.
- Equivalent reflections stay apart in the refinement; `braggfit reflections` writes their means.

## Weights

Without `weighting` the weights are 1/σ².

| `weighting` | meaning |
|---|---|
| `"common"` | Gives all the mean of the σ². |
| `"unit"` | Equal weights, for a list without σ. |
| `shelx` | The rule of the example. It also takes `c`, `d`, `e` and `f` of WGHT. A pattern takes `shelx` too, without `c` and `e`. |
| `"chi2"` | Multiplies the σ² by the reduced χ² of the list itself, fit after fit until it settles (the rule that FullProf's manual has for `Rmuc`). |

**`shelx`.** The first fit has the σ of the data, and the weights follow the calculated intensities from then on, also when
that first fit does not converge; a fit that ends before they are used says so.

**`"chi2"`.** Of several lists and patterns, one that the model fits badly counts less. For a list alone this changes the
esds only. The result says by how much. FullProf's own runs with it end where those with 1/σ² do, so a converted PCR leaves
it off and says so.

**Several phases.** A list with several phases has a number for each in `weights = { NiO = 4 }`, by which they are
multiplied after any other rule (`Rmua` of FullProf), and in `min_over_sigma = { PbSO4 = 3, NiO = 0 }`; a sum of
reflections has those of its last one. `weights` moves the balance of phases that share parameters, or that of a list and
restraints.

A point or reflection that alone makes most of chi2 is named with its values in every result.

## Formats

**`columns`** holds h k l I σ. After σ it may have the number of the domain, or those of the phase and the domain. A
negative domain says that its spot overlaps the next line. The file may begin with the lines `wavelength 0.8` and, for each
propagation vector, `wave 0 0 0.31`; the fourth column is then the number of the wave, 0 for a main reflection.

**`fullprof`** takes FullProf's list of several phases too (`dim 3` on its second line): the phases, in the order of the
project, and their domains.

**`white`** is FullProf's file of a crystal in a white beam (Laue or time of flight): each reflection has its own
wavelength, which its extinction follows, and the number of its scale becomes the domain.

- It names no phases: with several, give each its own list in its own `[[pattern]]`, with `phase` in
  `[pattern.data.intensities]` and `patterns` under the `[[phase]]`.
- Its equivalents are not averaged.
- For `partial` it has the real and the imaginary part in two more columns after the path, which FullProf does not read.
- It is refused for electrons and for X-rays with f′ and f″ from the table.

## Twins

A twin adds `<phase>/twin2`, `…3`, the shares of the domains, the first being the rest. `hklf5` brings the domains itself.

With `domain_scales` every domain but the first has instead a scale of its own, `<phase>/scale2`, `…3`, and
`<phase>/scale` is that of the first alone. Each is free, fixed or tied by itself, as
`"g/scale3" = { tie = "2 * {g/scale2}" }`: for a domain whose scale is known, or crystals measured one after the other in
one list.

## Magnetic domains

These differ in the moments alone and are given to the phase:

`magnetic_domains = [{ rotation = [[1, 0, 0], [0, -1, 0], [0, 0, -1]] }, { rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], conjugate = true }]`

has two after the first, with the shares `<phase>/domain2` and `<phase>/domain3`, the first being the rest.

- `rotation`, by rows for coordinates, has to keep the cell and turns the moments. With `turns_atoms = true` the atoms turn
  too, the propagation vector never.
- `conjugate` gives a helix its other sense.
- Where neither says it, as for a helix of several atoms with basis vectors, each basis vector has `domains = […]` beside
  `amplitudes`, with an entry of the same form for every further domain, and `{ amplitudes = 1 }` in `magnetic_domains`
  takes the first of them; the coefficients are shared.
- What the nuclei scatter is the same in all, and extinction weakens every domain by its own intensity.
- In a list of a powder every line is the sum over the domains, each with its share.

## Flipping ratios

A flipping ratio is the quotient of two sums over the domains, one for each direction of the spins, and there the nuclei of
a domain with `turns_atoms` turn as well.

**FullProf's list** of flipping ratios is read with `format = "fullprof"`. Its head has the wavelength and both
polarizations, and the field is the vertical of its UB matrix or, without one, the direction that gives the angles listed
for the reflections; a `flipping` of your own goes before them. `flipper` is the polarization with the flipper on over that
with it off, and may be above 1.

**Structure factors of the nuclei** come from the atoms. With `partial` those of the list (Nreal and Nimag) stand in their
place, as in FullProf, and only the moments follow the model. FullProf means by them the sum over a primitive cell, and in a
centrosymmetric group half of it, in 10⁻¹² cm: `partial` is 10, times the lattice points in the cell, times 2 with a centre
of symmetry.

**Domains.** FullProf reads shares beside flipping ratios and leaves them out, so a converted file has none: write
`magnetic_domains` yourself.

**Satellites** take ratios too, which FullProf has none of: the nuclei give them nothing, and the ratio is that of the
handed part of the moments alone, so a sine wave has 1 everywhere and a helix tells its sense. A satellite that falls on a
reflection of the nuclei interferes with them and is refused; give such a wave as k = 0. A map of the moments
(`braggfit density`) cannot be made from such ratios.

**Twins**, which FullProf does not have either, give quotients of the sums over the crystals. The field is the same for all
of them and so along other axes in each: the matrices of `twins` turn it, and where the file itself has the domains,
`flipping` also takes `twin_fields = [[0, 1, 0]]`, the field in the axes of domain 2, 3, ….

**Powders.** In a list of a powder the ratio is that of the powder line, once more our own and not of FullProf: the crystals
lie at every angle about the scattering vector, and in each of them the moments keep their place to the field, as in a
saturated soft magnet.

- `angle = 60` in `flipping` is the angle between the field and the scattering vector in degrees, 90 without it.
- Moments that the anisotropy holds to the axes of the crystal do not follow this.
- The handed part of a helix cancels in a powder, so its satellites have the ratio 1.
- Extinction weakens the mean over the crystals.

## Extinction and half the wavelength

With `half_wavelength`, |F|² of 2h 2k 2l times the share is added to that of h k l, with its own extinction at half of the
wavelength of the reflection; the absorption column of a `white` file then counts for both. Flipping ratios add it to both
of their intensities, for neutrons of λ/2 that are as polarized as those of λ.

For a crystal [`extinction`](phases.md#extinction) can also be `model = "anisotropic"`, with `<phase>/extinction11` to
`extinction23`. Beside patterns, a phase's extinction acts on the lists only, its widths, strain, size and line shifts on
the patterns only, and its texture on patterns and powder lists.

## Merge a list

`braggfit reduce crystal.hkl --format hklf4 --cell "5 6 7 90 90 90" --out merged.txt` merges the equivalents of a crystal before
a refinement, without a project. An AI client has `reduce_crystal_data`, and the window has Tools > Single-crystal data.

It prints the Laue classes that the cell allows with the R_int of each, R_int, R_meas and R_sigma in shells of d, the
reflection conditions that hold with the space groups that forbid the same, and what disagrees with its equivalents. For a
rhombohedral lattice on hexagonal axes it counts what follows the obverse condition, the reverse one, both and neither, and
gives the share of a domain in the reverse setting for each of the two twin laws, with the χ² that tells which one holds.

| option | meaning |
|---|---|
| `--group` | The symmetry to merge by. Without it the highest Laue class in which equivalents agree is taken. |
| `--friedel-apart` | keeps h k l from -h -k -l |
| `--transform` | changes the axes |
| `--wave "0 0 0.31"` | takes indices that are not whole for satellites |
| `--twin` | gives the law of a further domain |
| `--reject 5` | leaves out what is 5 σ or more from its equivalents |
| `--amplitudes` | for F in place of the intensity |

The merged list is read back as `columns`.

**Formats** are those above and these:

| format | file |
|---|---|
| `sxd` | a title, comments, a line with a Fortran format, then h, k, l, F² and σ up to a line 0 0 0 |
| `denzo` | a `.x` file, of which spots that go on in the next image are left out |
| `sca` | The merged list of Scalepack, with or without Friedel mates. One written with `no merge original index` is read as `"(3i4,25x,2f8.0)"` with `--skip` for the lines before its reflections. |
| `cif` | `_refln_` or `_diffrn_refln_` |
| `coll5` | .fsq and .col of the ILL |
| `d3` | The flipping ratios of D3 (.fli, .bpbres), of one temperature and field in a file. Merge them by a point group that leaves the field as it is, such as `2/m`, and give the merged list with `flipping` to a refinement. |
| `"(6x,3f7.3,2f10.2)"` | any Fortran format of h k l, the intensity and σ |

With `--indices 4` `columns` and a Fortran format have h k l m, as Jana writes them, with m the order of the satellite of
`--wave`; for up to three waves there are as many orders.

**A powder pattern of it.** `--powder powder.int` writes multiplicity × F² of every line of a powder, which a phase takes in
the place of its atoms: `intensities = { path = "powder.int", amount = "strength" }`. Name the space group for it with
`--group`, and look at the shells for reflections that were not measured, for the pattern lacks them.

### Magnetic and superspace groups

`--group` also takes the operations that generate a magnetic group or one of superspace, with semicolons between them, a
magnetic Hall symbol, or the symbols that `braggfit magnetic-group` and `braggfit superspace-groups` know: `--group "Pn'ma'"`,
`--group 62.448`, `--group "Pnma(0,0,g)ss0"` with a, b, g for α, β, γ. Those of superspace are in the axes of the tables,
for one wave.

- **Magnetic.** `--group "x,-y,z,-1; x+1/2,y+1/2,z,1; x,y,z+1/2,-1"` has 1 or -1 for the time as the last item: only what
  neither the nuclei nor the moments may give is absent, and the list tells what comes from the nuclei alone, the moments
  alone and both, with the mean I/σ of each.
- **Superspace.** `--group "-x1,x2,x3,x4+1/2; -x1,-x2,-x3,-x4"` with `--wave "0 0 0.31"` has one more coordinate for each
  wave: satellites are merged with their own conditions.
- **Orders.** `--order "2"` takes the satellites of that order and with them those of other orders that the group turns into
  them; with two waves an order is two numbers, `--order "1 -1"`. Without `--order` it takes the orders that the file has.
- Both kinds of operations go together, the time last. The waves must be ones that the operations take to themselves, their
  opposites or each other.

## Planes of the reciprocal lattice

`braggfit reciprocal-plane 0 0 1 --cell "5.411 5.411 5.411 90 90 90" --group "F m -3 m" --d-min 0.8 --out plane.svg` draws the
plane of the reciprocal lattice perpendicular to a direction u v w of the crystal, with dots for the nodes and crosses for
those that the group forbids, and prints how many there are, with the intensities and settings on it. An AI client has
`reciprocal_plane`, and the window has Tools > Reciprocal planes, where the body turns with the mouse and the pointer reads
the indices.

| option | meaning |
|---|---|
| `--level 1` | takes the plane with h·u + k·v + l·w = 1 |
| `--all-levels` | the whole body, seen from `--turn` and `--tilt` |
| `--wave "0 0 0.31"` | adds satellites |
| `--out` | writes a picture (`.png`, `.bmp`, `.svg`, `.eps`, `.ps`) or the list as `.txt` |
| `--in pbso4.toml --shown calculated` | takes cell, group and waves of a phase, and draws F² as discs whose area goes with \|F\| |
| `--shown observed` | has the F² that a refinement shared out of the pattern, in which lines that overlap are not measured apart |
| `--file crystal.hkl --format hklf4` | has the measured intensities of a crystal |
| `--as-measured` | Without it equivalents of the group get the same disc. |

**Index a crystal.** `--angles settings.txt --wavelength 1.5406` shows reflections as rings at the place their settings
give, one in each line: ω χ φ with 2θ = 2ω, or 2θ ω χ φ.

- With `--ub "0.2 0 0; 0 0.2 0; 0 0 0.1"`, the orientation matrix in 1/Å, the lattice is turned as the crystal is and each
  setting gets its h k l; without it the rings are in the frame of the diffractometer.
- `--distance 150` tells how many mm a flat detector stands from the sample, facing it at 2θ: each line then begins with the
  place of the reflection on it, x y ω χ φ or x y 2θ ω χ φ, in mm from its centre towards larger 2θ and up along the axis
  of ω.

## Find twin laws

**From the cell.** `braggfit twins --cell "3.84 3.89 11.7 90 90 90" --group "P m m m"` looks for the laws by which a crystal may
twin: rotations that bring its lattice, or one in `--index` (5) of its points, onto itself with a·a, a·b and so on within
`--tolerance` (0.03) of the lengths of both axes. It prints each law once for all that the symmetry of the crystal makes
equal, with the axis and angle, the obliquity of a twofold one, and the matrix for `--twin` and `twins`, which take h k l to
the indices in the twin. An AI client has `twin_laws`, and the window has Tools > Twin laws.

**From the domains as they were found.**
`braggfit twin-domains --ub "0.2 0 0; 0 0.2 0; 0 0 0.1" --ub "0 -0.2 0; 0.2 0 0; 0 0 0.1"` gives the law from their UB matrices,
the domain that the indices are of first, all on the same axes and in the same frame, UB taking h k l as a column. In their
place `--supercell` has a, b, c of each domain in the axes of a smaller cell that all share, and `--axes` with `--cell` the
directions of a, b, c of each in one frame. It prints the angle between the domains and how many reflections fall together.
An AI client has `twin_domains`, and the window has it in Tools > Twin laws, "By the domains found".

**Merge a twin.** `braggfit reduce` counts a reflection of a twin with the measured one if its indices are whole within
`--tolerance`, or, with `--overlap 0.5`, if it is within half a degree. `--domain-group "R -3 m"` beside a `--group` of
lower symmetry leaves out what the space group of the domains forbids in each of them, and yet merges only what `--group`
makes equivalent.
