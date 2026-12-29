# Peaks, instrument widths and indexing

From a pattern alone to the cell, the possible space groups and the propagation vector. No structure is needed. The
[guide](../guide.md) has a worked example of an unknown phase.

- [Input for an unknown sample](#input-for-an-unknown-sample)
- [Find the peaks](#find-the-peaks)
- [Peak lists for other programs](#peak-lists-for-other-programs)
- [Instrument widths](#instrument-widths)
- [Size and strain](#size-and-strain)
- [Widths of a refined pattern](#widths-of-a-refined-pattern)
- [Look for the cell](#look-for-the-cell)
- [Compare cells and space groups](#compare-cells-and-space-groups)
- [Propagation vector](#propagation-vector)
- [Brillouin zone](#brillouin-zone)

## Input for an unknown sample

`braggfit peaks` and `braggfit index` need no `[[phase]]`; this is a complete `data.toml`:

```toml
[data]
file = "unknown.xy"      # 2theta and counts, from the folder of this file
sampling = "point"
weighting = "sqrt"       # only without a column of uncertainties

[instrument]
wavelength = 0.8265      # Å
polarization = 0.95      # 0.5 for an unpolarized tube without monochromator
# polarization = { monochromator = 26.6, mosaic = 1.0 }   # a crystal at that 2θ in the beam of such a tube
```

The formula of a monochromator is under [Polarization](data.md#polarization).

## Find the peaks

`braggfit peaks` lists the peaks of a pattern with their place, d, width, height and area, each with its uncertainty. A new
search replaces the list, and none of this changes the model or its refinement.

- A peak is listed if it stands out by `--significance` of its standard deviations, 5 unless told otherwise. Data without
  uncertainties get them from their scatter.
- A top broader than the others is listed as two lines where these fit it better than one.
- A bump whose like stands beside other strong lines too belongs to the shape of the lines: it is listed, but not used.
- A peak only about one data point wide is not told from scatter.

| option | meaning |
|---|---|
| `--save` | Keeps the list, which belongs to the project. |
| `--add`, `--remove`, `--unused` | Change the list. |
| `--within 3=0.02` | How far a cell may place the reflection of peak 3 from it. Without this it comes from the fit: 3 esd, at least a third of the width or 0.03°. |
| `--smooth polynomial:7` | Looks for the peaks in counts smoothed by a parabola fitted around each point. |
| `--smooth fourier:6` | The same with no period shorter than 6 points left. |
| `--threads` | Limits the processors that find and fit the peaks, also where `braggfit index` and `braggfit propagation` look for them first. The peaks do not depend on it. |

Smoothing is for looking and searching only: peaks and model are always fitted to the measured counts, and the search
allows for neighbours that smoothing has made alike.

**Window:** Tools, Peaks of the pattern. It draws the smoothed curve while it is open.

**AI client:** `find_peaks`, `edit_peaks` and `list_peaks`. `find_peaks` and `plot` take `smoothing`, and over MCP `threads` is the
same limit.

**Lines of other wavelengths.** "Other lines" in the same tool shows where the planes under the pointer, or of the chosen
peak, reflect Kα2, Kβ and Lα of tungsten as well, for tubes of Cr, Fe, Co, Ni, Cu, Ga, Mo, Rh and Ag, and any wavelength
typed there. An AI client has `other_lines`. A weak peak there is not of the sample.

## Peak lists for other programs

`braggfit peaks data.toml --table found.dic` writes the peaks that are used as an input file for another program that looks
for the cell. The ending says for which:

| ending | program | tried |
|---|---|---|
| `.dic` | DICVOL | in the program |
| `.tre` | TREOR | in the program |
| `.ito` | ITO, which wants 20 lines at least | in the program |
| `.mcm` | McMaille, which wants 12 lines at least and the file renamed to `.dat` | only against the published description and examples |
| `.cdt` | CRYSFIRE | only against the published description and examples |

The shifts of the pattern are taken off, and the settings are the usual ones of the program, to be changed in the file.
Times of flight and energies go as d, for CRYSFIRE as the angles they have at 1.5406 Å. The window's Export… in the same
tool and `export` with the kind `peaks` over MCP write the same files.

## Instrument widths

All peaks in use of the list are fitted together with one law of their widths: U, V, W, X, Y and, if the pattern has it,
the axial divergence. The place and the area of each peak are free, so neither a cell nor a structure is needed. The
pattern should be that of a standard whose grains are large and free of strain. A constant can be held at a value.

- **Window:** Tools, Instrument widths. The picture has the width of each peak by itself beside the law. A peak far above
  it is of something else or is two, and is better taken out of the list.
- **Command line:** `braggfit peaks data.toml --widths widths.irf --refine U,V,W --hold X=0,Y=0`, with the peaks that it finds
  or, with `--keep`, those of a saved project. `--to-pattern` with `--save` gives the widths to the pattern.
- **AI client:** `fit_resolution`.

The result goes to one of these:

- the pattern,
- a resolution file of FullProf (`.irf`, read with Res = 1, over times 5, or 6 for `crossover`),
- the values of an instrument (`.json`) for new projects.

### Times of flight

The constants are those of the pattern: σ² and γ by powers of d and what its pulse has. The place of a peak is the time of
its pulse and not the top of the curve.

| pulse | constants besides σ² and γ |
|---|---|
| `back_to_back` | the rates α and β |
| `ikeda_carpenter` | the times 1/α and 1/β, and κ |
| `crossover` | the times of both kinds of neutrons |
| `symmetric` | none |

`crossover` and `crossover_width` stay at the pattern's values unless they are asked for, since the calibration has them
too. Two constants of `back_to_back` are laws of other programs that the pattern has no parameter for, `alpha_over_d2`
(α by 1/d²) and `beta_over_d` (β by 1/d); with one of them the file and the pattern get a list by d-spacing (Res = 5) in
place of the law.

### Each peak by itself

After the law, "of its own for every peak" fits σ², γ, α, β or κ of each peak by itself (`each` over MCP, `--each` on the
command line), and the file and the pattern get such a list too. For other pulses than `back_to_back` FullProf's files
have lists of σ² and γ only: single values of the pulse are then told but neither written nor given to the pattern.

### Error of the places

With an "error of the places" above 0, in steps from one point to the next, the distance of every point to the curve is
made least along both axes (orthogonal distance regression). This is for sharp peaks on few points or an axis that is not
exact. Over MCP it is `place_error`.

## Size and strain

`braggfit peaks data.toml --williamson-hall sample.whp` gives the size of the crystallites and the strain in them from the
breadths of the peaks in use, and Tools, Size and strain draws it. An AI client has `williamson_hall`.

β* is the area of a peak over its height, in 1/d. D is averaged over the volume, in Å, and ε is Δd/d.

| line | law | for |
|---|---|---|
| Williamson and Hall | β* = 1/D + 2ε/d | adds the two breadths |
| average of size and strain | (β* d)² = β* d²/D + (2ε)² | a Lorentzian of the size and a Gaussian of the strain |

`--without-instrument` takes off the widths that the pattern has, with its resolution file, its Gaussian and its
Lorentzian part each by itself, so they have to come from a standard; it is for scans of angles only. Without it the size
comes out too small.

The points go to a file of WinPLOTR with their h k l, 0 0 0 if no phase has a reflection there: 1/d and 1000 β* in `.whp`,
β* d² and (β* d)² in `.ass`.

## Widths of a refined pattern

`braggfit resolution lab6.h5 --out lab6.irf` writes the widths that a refined pattern has as a resolution file, to be read for
other samples. The sizes, strains and own widths of the phases belong to the sample and are left out. In the window it is
"Widths of …" under Export, over MCP `export` with `widths`.

For times of flight it is a file for Res = 5 with the calibration and a list of σ² and γ at 100 d-spacings over the range
of the data, with α and β in the list for `back_to_back` and as constants for `ikeda_carpenter`; `difB` has no place in
it. With the pulse `crossover` it is for Res = 6, where `difA` has none.

## Look for the cell

`braggfit index` looks for the cell from the first 20 of these peaks (`--lines`), in all crystal systems or in those of
`--systems`. Up to five of them may belong to another phase (`--impurities`, up to all but five), and the places may have
a zero shift. A peak that is wider than its neighbours counts as several merged ones, and its place as less sure.

**Window:** Tools, Cell from the peaks. **AI client:** `index`, `compare_cells` and `add_cell`, followed by `le_bail`;
`job_status` with `cell` gives the indices of another cell.

### Methods

- **Trial** of small indices and **dichotomy** of the cell edges look for themselves; the second then only confirms a good
  cell of the first.
- **`--methods zones`** looks for planes of the reciprocal lattice among the lines and puts them together to orthorhombic,
  monoclinic and triclinic cells. High indices do not trouble it, as they come where one axis is short; when no cell is
  sure and the first six peaks lie in one zone, a note says so. Where one zone holds nearly all of the 20 lines, this
  method takes further ones, up to 60, until some lie beside it: only those give the third axis.
- **A zone that is known** is given by the d of two reflections and the angle between their vectors
  (`--zone "4.157 2.94 90"`) or by the places of two peaks (`--span "11.41 16.16"`), and none is looked for then.

Without a clear answer in the high symmetries the low ones take long: the search ends after 5 minutes (`--minutes`) with
what it has, and says so.

### What is known of the cell

This shortens the search. The edges and β are those of the setting that is told.

| option | meaning |
|---|---|
| `--longest 12 --beta 90,125` | the longest edges and the angle |
| `--least-volume` | the smallest volume |
| `--volume` | The largest volume. It comes from the stretch where the lines are densest, with at least 40 % of the places seen there in the triclinic and monoclinic systems, 33 % in the orthorhombic and 20 % in the others; give it where more are missing. |
| `--weight 203.8 --density 4.71` | the weight of a formula unit with the density, of which the cell then holds a whole number within a tenth of the density (`--density-error`) |

### Judge a given cell

`--try "4.16 4.16 4.16 90 90 90"` looks for nothing: this cell, and others given the same way, is refined on the peaks and
judged, with the indices of every line.

`--try-file found.sum` takes the cells of a summary of CRYSFIRE instead, which other programs filled; the same cell found
by several stands there once. This was tried on the lines that the CCP14 tutorials show, not on a file of the program
itself. Over MCP it is `cells_file` of `index`, in the window "From .sum…" under What is known of the cell.

### Ranking

- The cells are ranked by the ln of the odds against so good an agreement by chance, for as many cells and choices of
  left-over lines as were possible, and told with de Wolff's M(N), F of Smith and Snyder and the indices of every line.
- With many lines left over cells of chance have an M of 50 as well, but a rank below 0 mostly. A `NOTE` says when the
  rank is below 10, or when the next cell is about as good.
- A cell is called centred only if enough of its lines are seen to tell.
- Each cell is tried against the smaller ones that explain the same lines.

### A plain list of places

`braggfit index lines.txt --as d` takes the list of a table or another program: a text file with a place on each line, d in Å,
`q` = 2π/d in Å⁻¹, or `2theta` in degrees with `--wavelength 1.5406`. A second number on a line is the error of the place,
not an intensity; `--error 0.01` gives one for all, and without either it is 0.02° of 2θ or 0.0015 Å⁻¹ of q. Only angles
have a zero shift. There is no pattern then to compare the cells with, nor for `--lebail`. Over MCP it is `places` of
`index`, in the window "A list of places instead".

### Mixtures

Give more lines and leave more of them over, say `--lines 40 --impurities 30`, and the number of phases with `--phases`:
the peaks that the first cell explains are taken out of use, and the next cell is looked for in the others.

## Compare cells and space groups

After the search the first three cells (`--compare`, 0 for none) are fitted to the whole pattern without a structure, each
with all space groups of its lattice, and a cell called P with the centred groups too. Groups that forbid the same
reflections stand in one row, since only the structure tells them apart.

`behind` is the ln of the odds of the best row against this one; below 5 the pattern does not decide, and a `NOTE` says so.
A wrong cell falls behind because it leaves peaks unexplained or needs reflections where there is nothing.

`--lebail fit.json` writes a project with a phase of that cell without atoms and its Le Bail fit; `--cell` and `--group`
choose others than the best for the first phase, `--name` names the phase.

Which space groups go with the intensities of a finished fit is told by
[`braggfit absences`](symmetry-and-cells.md#space-groups-from-the-intensities).

## Propagation vector

`braggfit propagation` looks for the propagation vector k of the first 24 peaks (`--lines`) that no phase of the pattern
explains; with `--all-peaks` also of those at a reflection, for the difference of a cold and a warm pattern. It needs the
cell and the group of the phase.

The special points of the Brillouin zone come first, then its lines, planes and any other vector (`--up-to`). What is free
in k is refined on the places, with its esd. A fifth of the peaks may belong to something else (`--impurities`). Where one
vector leaves peaks over, two are tried.

| option | meaning |
|---|---|
| `--commensurate` | keeps to fractions up to eighths |
| `--orders 2` | counts satellites at 2k too |
| `--points 90` | Sets of special points, the zone centre included, come first: if one, two or three of them together explain at least 90 % of the peaks, the smallest such sets are the answer, and lines, planes and general vectors are not tried. |

**Rank.** It is the ln of one over the number of vectors that would do as well by chance, so a special vector needs fewer
peaks than a general one: with six peaks a vector without a special place cannot be told from chance, and a `NOTE` says so
below a rank of 3.

**Letters.** Special places are given with their letter and as an expression, such as `line Λ (0, 0, u)`. The letters are
those of Cracknell, Davies, Miller and Love for the standard axes of the lattice, from the tables of Y. Hinuma et al.,
Comput. Mater. Sci. 128, 140 (2017); planes and general vectors have none there.

**A larger cell instead.** With `--supercell 4`, or `--supercell 2,2,6` for each edge, it looks for a multiple of the cell:
each is judged by R, the sum over the peaks of the distance in 1/d to the nearest reflection as a part of 1/d, and by the
figure of merit 100/(R · reflections). Only how far the first is ahead of the second says something. If no multiple
explains the peaks, the vector is no simple fraction.

A cell that is a little off hides the right multiple. `--cell-within 0.02` lets the edges move by so many Å,
`--cell-within 0.02,0.1` the angles too, by degrees, and six numbers each constant on its own; what the symmetry ties stays
tied. Cells spread over this room are tried, and for each multiple the best of them are refined on the peaks, so there
must be clearly more peaks than free constants.

**Window:** Tools, Propagation vector. From there the vector goes to the phase, as satellites of a Le Bail fit or on to
the moments of its atoms; two vectors that belong together go on together. **AI client:** `propagation_vector`, followed by
`set_magnetic`.

## Brillouin zone

`braggfit zone cold.toml` gives the first Brillouin zone of a phase: its faces, and the special points and lines with their
letters in one part of it that the symmetry repeats. The propagation vectors of the phase, and each
`--vector "0.5 0 0.5"`, are moved into this part and named.

**Window:** Tools, Brillouin zone draws it in 3D, points as balls, lines in blue, vectors in orange; a button beside a
vector that was found leads there too. **AI client:** `brillouin_zone`, and `export` of `picture` with `zone` writes the
picture.
