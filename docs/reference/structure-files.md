# Structure files, reports, pictures and simulated data

- [CIF of a structure](#cif-of-a-structure)
- [Magnetic CIF](#magnetic-cif)
- [CaRIne, PowderCell and STRUCTURE TIDY](#carine-powdercell-and-structure-tidy)
- [Archive CIF](#archive-cif)
- [Structure report](#structure-report)
- [Drawings for other programs](#drawings-for-other-programs)
- [The structure in 3D](#the-structure-in-3d)
- [A picture without a window](#a-picture-without-a-window)
- [Simulated powder data](#simulated-powder-data)
- [Simulated crystal data](#simulated-crystal-data)

## CIF of a structure

`braggfit cif lab6.h5 --out lab6.cif` writes the structure of a phase as CIF, with esds after a fit. A phase that differs between
the patterns needs `--pattern`.

The file has the number of the space group, the volume of the cell, the radiation, the wavelength and the R factors, with a block
of its own for each of several patterns; Z and the formula only where the CIF of the phase gives Z. No temperature is known here:
add `_diffrn_ambient_temperature` yourself.

**Window:** Export. **AI client:** over MCP it is `export` of `cif`.

## Magnetic CIF

With `--out a.mcif`, or `path` in `.mcif`, it is a magnetic CIF: the cell after which the moments repeat, the operations with time
reversal that keep them, and one atom of each orbit.

- Atoms of one site that the moments tell apart are named `Mn1_1`, `Mn1_2`.
- The magnetic space group is given by its operations, not by its number or symbol.
- Moments have esds only for k = 0 and components by atom.
- A wave that does not repeat within 12 cells, and a modulated phase, are refused; `braggfit draw` writes some of their cells.
- The operations and moments are tested against structures worked out by hand, and the file read back gives the same pattern.
  VESTA 3.5.8 read one of nine cells with its atoms and moments.

## CaRIne, PowderCell and STRUCTURE TIDY

With `--out a.ace` the structure goes to CaRIne, with `.cel` to PowderCell and with `.stin` to STRUCTURE TIDY, over MCP and in the
window by the same endings. These hold the cell, the group and the atoms, no moments and no tensors, and a modulated phase is
refused.

- **CaRIne** gets every atom of the cell with the charge its CIF gives and the covalent radius.
- **PowderCell** gets the number of the group where this says all; another setting, or a group with two origins, goes out as
  `RGNR 1` with every atom of the cell.
- **TIDY** needs a setting of the tables, a monoclinic one with the axis b, and others are refused.

The layouts of CaRIne and PowderCell follow files and pages shown in public; neither program was run.

## Archive CIF

`braggfit archive lab6.h5 --out lab6-archive.cif --with items.cif` writes the whole refinement as one CIF for an archive or a journal, by
the names of the core and the powder dictionary of the IUCr:

- a block for each phase with its density, bonds and angles,
- one for each pattern with every point, its weight and curves, the reflections, the agreement and the weight fractions;
- one phase with one pattern share a block.

What counts as a bond is judged as in the picture of the structure: up to 1.15 times the sum of the covalent radii.

**What is not known here.** `--with` names a CIF with the authors, the temperature, the instrument and so on. A block named like a
pattern or a phase goes to the block of that, any other to the first; an item with the value `?` is left out, and one that the
refinement already gives is refused.

**Left out.** Moments and waves are left out with a remark, and so are flipping ratios and the points of a G(r), for which these
dictionaries have no names.

**Window:** Export. **AI client:** over MCP it is `export` of `archive`, with the further file in `items`.

## Structure report

`braggfit archive lab6.h5 --out lab6-report.html --with items.cif --picture lab6.svg` writes the same as a structure report for people:
tables of the crystal, the measurement, the refinement, the atoms, the distances and the angles, with the plot of each fit and the
number of points and reflections in place of their lists. The file stands alone, a picture given is put into it. The title and the
authors are those of `--with`.

An ending `.tex` gives the report for LaTeX: the plots are drawn in it with TikZ, and it names the picture (PNG, JPEG or PDF), which
stays beside it.

**Window:** the picture is chosen together with the CIF. **AI client:** over MCP the picture is `picture`.

## Drawings for other programs

`braggfit draw lab6.h5 --out lab6.vesta --reach 3.1 --centre La --corners B` writes a phase for a program that draws it, with the moments
as arrows, bonds, and polyhedra around the centre. The ending picks the program:

| Ending | For | Content |
|---|---|---|
| `.vesta` | VESTA | as many cells as the waves need to repeat, `--cells 1 1 4` for others |
| `.mcif` | | the same |
| `.fst` | FullProf Studio | holds the waves |
| `.sch` | SCHAKAL | every atom of the cells drawn in P 1, without occupancies and moments, which the format does not have |
| `.dat` | STRUPLO or STRUVIR | the same; STRUPLO draws polyhedra with 4 or 6 corners and no bonds, so it needs `--centre` |

Occupancies are averages over the waves.

**Arrows.**

- `--arrows displacements` shows what the waves of a modulated phase do to its atoms.
- `--envelopes` adds to `.fst` the ellipses that moments go round from cell to cell, which FullProf Studio draws for atoms with one
  wave only; in the window it is a box beside that button.
- `--domain 2` draws the moments of that magnetic domain of the phase, 1 being the first; in the window it is the field "domain".

**What symmetry lets the atoms do** is drawn one part at a time, with the model as it is:

- `--amplitudes Q1` shows what this mode alone does, from where all amplitudes are 0, and is drawn for 1 where the amplitude is 0.
- `--wave 0,0,0.5 --representation 2` shows the displacements of one representation of a wave vector, numbered as
  `braggfit representations` does with `--displacements`, with the coefficient 1 for the first basis vector of each orbit, or for
  `--atoms Pb --vectors 1,3`.

Over MCP `structure` and `export` of `drawing` take it as `mode`. In the window "Draw this representation" stands under the basis
vectors, and the 3D view has a list of the amplitudes beside the name of the phase; "Export these arrows…" writes the file.

**With a map.** `--map lab6.grd` lets VESTA open a map of `braggfit density` or `braggfit valence-map` with the structure; it lies
in the folder of the drawing, whose cell must be that of the map, so one cell is drawn, also of waves that need more. In the
window it is the field "map". Its surface lies halfway between the highest maximum that is at no atom and the lowest atom above
that, and what it leaves out is printed.

**Window:** "Export a drawing…" under the polyhedra. **AI client:** over MCP it is `export` of `drawing`.

**What was tried.** The files follow the published descriptions, for `.vesta` an unofficial one (vestacrystparser), and the tests
read them back by those. VESTA 3.5.8 read `.vesta` (atoms, ellipsoids, moments, bonds, polyhedra and the map), `.mcif`, the CIF of
`braggfit cif` and `.grd`, and wrote the same numbers back; how long it draws the arrows and at what height the surface was not
looked at. `.fst` was not opened in FullProf Studio, nor `.sch` and `.dat` in their programs.

## The structure in 3D

In the window "Structure" beside "Pattern" shows the phase in 3D: atoms as balls by element, bonds, the cell with its axes. It
follows every change and undo, and shows the best run of a search on request.

**While something runs.** While a refinement of the project runs, the pattern and the structure show its latest step, and go back to
the model if it is stopped or fails; drawing gets at most a twentieth of the time, so a short fit shows only its end. While a series
runs they go from file to file, each with its own data. Over MCP `plot` with the running `job` and `structure` with `running` show
the same.

**Atoms and bonds.**

- A click on an atom gives its place and the distances around it.
- A bond is drawn up to 1.15 times the sum of the covalent radii, between two metals only where the phase has no non-metal;
  "Longest bond" sets a length instead, and each pair of elements in the list beside the view can be switched off.
- A place that atoms share is a ball in sectors by occupancy, white where it is empty.

**The list beside the view** also has several cells, polyhedra around the atoms of an element, the size of the balls or ellipsoids
that hold an atom half of the time, and, where the phase has them, moments with the envelopes of those that turn from cell to cell
and the displacements of its waves.

**Part and direction.** "From … to …" draws any part of the crystal instead of whole cells, and the view can be turned to a
direction [uvw] or to the normal of the planes (hkl).

**Surfaces.** "Surface of" draws the last Fourier or bond valence map as surfaces of one value: yellow at the level and blue at the
same level below 0, green for a bond valence map. The balls have 0.35 of their size beside it unless you chose one, so that they do
not hide it.

**Save it.** "Save picture…" writes what is seen in twice the size on white, as `.png` or `.bmp`. Over MCP it is `structure`, and
`export` of `picture` writes the file; both give a picture only from a server that runs in the window.

## A picture without a window

`braggfit-gui picture model.toml model.png` writes it without a window, with the same renderer, also of a CIF. It needs a graphics card or
a driver that stands in for one.

Its options are named after the list beside the view, as in
`braggfit-gui picture lab6.h5 lab6.png --plane 1,1,0 --cells 2 2 1 --without-bonds La-B --surface difference --level 0.4`, and
`braggfit-gui picture --help` lists them: the eye along an axis or a direction, polyhedra, ellipsoids, arrows, the surface of a map in a
file, and one mode as for `braggfit draw`.

## Simulated powder data

`braggfit simulate model.toml --out made.xye --seed 1 --counts 10000` writes data as a counter would give them for the model: the
calculated pattern with Poisson noise, 10000 counts expected at its highest point; without `--counts` the calculated intensities are
the counts.

- The data keep the scale of the model, and σ is that of the expected counts, so that a refinement of the same model gives χ² near
  1; where under one count is expected σ is that of one count, and χ² is lower.
- The same seed gives the same data.
- `--from`, `--to` and `--step` set the points, and `[data]` may then be left out.

**Window:** Tools ▸ Simulated data. **AI client:** over MCP it is `export` of `simulated`. Both open an input without `[data]` or
start one from CIF files alone, to simulate from given steps.

## Simulated crystal data

`braggfit simulate-crystal model.toml --out made.hkl --from 5 --to 60` writes every reflection that a single crystal of a phase
has between two angles, equivalents and satellites each for itself, as a list for `[data.intensities]` with `format = "columns"`.
The values are F² of the cell, at a scale of 1, with extinction; an anisotropic one and magnetic domains count too, though a
powder pattern refuses both.

- `--wavelength` takes another than the pattern's, and `--phase` chooses among several.
- With `--counts 10000` for the strongest the values have Poisson noise and σ, else σ is 0, which needs `weighting = "unit"`.

**Flipping ratios.** `--field 0,0,1` with `--polarization` and `--flipper` writes flipping ratios instead, of satellites too, for a
field along a, b, c, and `--orientation` with the nine numbers of UB, by rows and in Å⁻¹ without 2π, takes the field along the
vertical third axis; with `--counts` the ratios of fewer than 10 expected counts are left out. Setting angles are not written.

**Window:** the second part of Tools ▸ Simulated data. **AI client:** over MCP it is `export` of `simulated_crystal`.
