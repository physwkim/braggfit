# hrpd-rs

Powder diffraction Rietveld and Le Bail refinement on merged patterns, on top of
[PhaseSmith](LICENSE-PhaseSmith). Design: [docs/design.md](docs/design.md).
New here? Start with the [user guide](docs/guide.md), also as a [PDF](docs/guide.pdf).

```sh
cargo build --release
scripts/fetch-nist-660c.sh
hrpd=target/release/hrpd
$hrpd params   examples/lab6.toml
$hrpd calc     examples/lab6.toml --out calc.xy --data data.xy
$hrpd simulate examples/lab6.toml --out made.xye   # data with the noise of counting for the model
$hrpd rietveld examples/lab6.toml --calc fit.xy --data used.xy
$hrpd lebail   examples/lab6-lebail.toml
$hrpd rietveld examples/lab6.toml --save lab6.h5   # a saved project is an input like a .toml
$hrpd sequence lab6.h5 run/*.xye --table run.csv   # one model against file after file
$hrpd peaks    data.toml --table peaks.txt   # places, widths and heights of the peaks, no structure needed
$hrpd index    data.toml   # the cells that explain those places
$hrpd propagation cold.toml   # the propagation vector of the peaks that no phase explains
$hrpd cell     "3.988 3.988 3.988 60 60 60"   # the usual cells of a lattice, from any of its cells
$hrpd axes     lab6.h5 LaB6 "1 0 1; 0 1 0; -1 0 0" --save turned.h5   # a phase on other axes of its lattice
$hrpd search   examples/search.toml --save solved.h5   # positions of the atoms from the intensities
$hrpd rietveld solved.h5 --stages examples/search-stages.toml   # and their refinement
$hrpd search   examples/moments.toml --save solved.h5   # magnetic moments, with oriented crystals
scripts/validate-nist-660c.sh   # certified lattice parameter on all 20 specimens
scripts/validate-4b-sim.sh <dir>  # simulated 4B patterns (local data)
scripts/validate-reference.sh <dir>  # physics terms against independent tables (local data)
python3 -I scripts/validate-public.py <dir> [set …]  # published real patterns (local data)
```

`hrpd mcp [input] --folder DIR [--export DIR]` serves a project to an AI client over stdio; `--http PORT` serves
it on localhost with the token in `HRPD_MCP_TOKEN`, or a random one printed on stderr.

`examples/lab6-4b-sim.toml` is a synchrotron pattern of a line detector. Its data are too long for the repository; write them
first with `hrpd simulate examples/lab6-4b-truth.toml --from 5 --to 70 --step 0.003 --counts 50000 --out examples/lab6.xye`,
and `hrpd rietveld examples/lab6-4b-sim.toml` finds the values of the first file again. The other examples have their data here
or from `scripts/fetch-nist-660c.sh`.

`hrpd-gui [input]` needs system libraries that a desktop has and a bare server lacks. On Debian and Ubuntu they are
`libxkbcommon0`, `libxkbcommon-x11-0`, `libwayland-client0`, `libwayland-egl1`, `libx11-6`, `libx11-xcb1`, `libxcb1`,
`libxcursor1`, `libxi6`, `libfontconfig1`, `libdbus-1-3`, and `libvulkan1` or `libegl1` with the driver of the graphics card;
`xdg-desktop-portal` with the part for the desktop gives the file dialogs. The command line needs none of them.

`hrpd-gui [input]` opens the project in a window. "AI client" in its menu Tools switches on the same server for the
project in the window, and shows the address and the token. The steps of a refinement are on the left (Ctrl+1 to Ctrl+7), the
parameters of the chosen one on the right, and Result, History and Series open below the plot (Ctrl+J). The box of a step
refines those of its parameters that a first refinement takes, or fixes them; every parameter is in exactly one step, and the
MCP tools list and free them by the same steps (`group`). "Add correction" lists the corrections by what they are for; the
pointer over one, or over the name of a field, shows what it does, and over its title the name that `set_model` and a project
file have for it.
If the window ends without being closed, by a fault of its own or because the display is gone, it leaves what was not saved
in `recovered/` of its settings folder (`~/.config/hrpd`), and the next window offers to open it. A process that is killed
cannot do that.

While the server is on, a line below the menus says what the AI does, with "Stop" for a job of its own, and a click on it lists
its last calls. What it changed since the last action of the person is counted there and marked "AI" in the lists; "Undo AI
changes" goes back to how the person left it. With "Read only" every tool that changes or writes something is refused. An AI
sees what is on the screen by `view_state`, and `point_at` marks a parameter or a range of a pattern with a few words, without
moving the view: "Go there" does that.

"New…" (Ctrl+N; over MCP `new_project`) starts a refinement from data files and CIF files, without an input file. Several data
files are one joint refinement; a run of patterns against temperature or time belongs in Series. The values of the instrument
are kept with "Save instrument…" in a named JSON file and chosen again next time. A value that is not known stays empty (`null`
in the file): the form names it, and does not create the refinement as long as the calculation needs it.
"From file…" also reads the instrument parameters of GSAS-II (`.instprm`) and GSAS (`.prm`, `.ins`, `.inst`, `.iparm`: profile functions 1 to 5
for one wavelength and for times of flight) and a resolution file of FullProf (`.irf`), and says what it converted and what it
left out. "X-ray tube" (`tube`, such as `Cu`) enters the Kα1 and Kα2 lines of a tube. "Import" (`import_model`) puts such a file onto a pattern of the open project. A file for times of flight goes onto a
pattern of a bank only: it sets the angle, difC, difA and zero, the pulse and the widths.

"background points" above the curves places points of the background: a click makes one, dragging moves it, Shift+click removes
it. The first two take the place of the polynomial. New points are fixed; their heights are the parameters
`pattern/background/point1`, …, which step 3 refines, and a point placed later leaves the refined heights of the others alone.
"broad peak" beside it adds one where glass or a sample holder scatters: drag from one foot of it to the other. Its position,
area and widths are then parameters too, and the widths take two numbers, "8 12", where the sides differ.
Over MCP they are the part `points` of the background in `set_model`.
"Find points" there replaces them by points found in the data that are shown: the range is divided into 15 parts, or as many as
the field beside it says, and each gives the mean of its lowest stretch, unless that lies within a peak. `find_background` does
the same over MCP and `find_points = 15` under `[background]` of an input file.

Export > "Plot image…" writes the pattern, range and scale on the screen in the format of the name's ending: `.png`
and `.bmp` are made of pixels, `.svg` of lines and text, `.eps` of lines for a text and `.ps` the same on an A4 page to print. The tools `plot` and `export` (kind `plot`) draw the same picture from the same numbers.
Regions that are left out of the fit are shaded in it.
"plot axis" beside "√ scale" draws the pattern over d, Q or 1/d instead of the axis it was measured on, and so do both
pictures; `plot` takes `over`: `measured`, `d`, `q` or `s`. Only the drawing changes: ranges, regions, peaks and points of the
background stay on the measured axis. d comes from Bragg's law with the first wavelength, without zero and displacement, or
from the calibration of the detector for times and energies.
The numbers of the curves are a table; `--out calc.itx` of `calc`, `--calc` of a refinement, and Export > "Curves of …" (`export` of
`curves`) write them as Igor Text if the name ends in `.itx`, and with tabs and a line of titles, as KaleidaGraph and spreadsheets open it, with `--out calc.tsv`.

"Overlay" beside a line of History lays the calculated curve of that snapshot, and its difference, under those that are
shown. `plot` does the same with `against`.

A project saved as `.h5` is also its result, a NeXus-style HDF5 file that silx, h5py and any other HDF5 reader open: an entry for
each pattern with the axis, observed, σ, calculated, background, difference and one curve per phase (`data`), the reflections
of each phase, and an entry `refinement` with the values, esds, units, covariance, R values and whether the fit converged.
All this belongs to the current snapshot and is written for others: hrpd opens only the group `/project`, which has the whole
history. A name ending in `.json` gives the project alone as text; files of both kinds stay readable. The intensities of
a Le Bail fit are saved with it, so that a reopened project shows its curves; a file from before version 29 does not have them.
`hrpd sequence … --table run.csv` makes `run-sequence.h5` beside the table.

`hrpd rietveld … --cycles fit.xy` writes the calculated pattern at the start and after every iteration as the refinement runs:
`fit-0.xy`, `fit-1.xy` and so on, over all stages. Export, "Iterations of …" and `export` with the kind `cycles` write those of
the last refinement as one table with a column for each.
`hrpd sequence … --cycles fit.xy` does it for each file, `fit-2-0.xy` being the start of the second and `fit-0-0.xy` that of the
stages before the files. Tick "keep those of every file" in Series, or give `run_sequence` `cycles`, to export those of a file afterwards.

`sampling` under `[data]` is required. `"point"` is a step scan. `{ bin_width = 0.010 }` is a histogram
such as mythen-reduce writes, and the model is averaged over each bin.
A width above the step of the data is refused, one below it brings a warning.

`file` may also be data of GSAS with constant steps of 2θ (`.fxye`, `.gsa`, `.raw`), whose angles are hundredths of a degree.
It may be as a diffractometer or a program left it, which is told by what stands in it: `.xrdml`, `.udf` and `.csv` of PANalytical,
`.uxd` of Bruker, `.ras` of Rigaku, `.cpi` of Sietronics, `.chi` of Fit2D, the `GENERAL` and `IGOR` files of RIETAN, first angle, step and
last angle with the counts after them, the profile in a powder CIF, and two or three columns under lines of titles. Scans of
one file over different angles are put together by their counting times. What was put together, multiplied in or left out is said
under the pattern.
`file` may be an HDF5 file with an NXazint1d entry, as MAX IV's azint writes it, on its own or beside the 2D data.
`frame = 3` picks one of several. The axis may be 2θ or q. The wavelength is taken from the monochromator and can be left out
under `[instrument]`; the rounded energy is not used. Bins without a value are left out. Without `I_errors` the
`weighting` has to be given: normalised intensities are not counts. What else the file says, such as a monitor
that was not applied, is printed. Every number in the entry with one value for each frame,
such as the temperature of the sample, goes with the frame into the results of `hrpd sequence`.

`weighting` under `[data]` is `"sqrt"` for raw counts without a third column, or `"unit"`. `"likelihood"` takes the weights
from the calculated pattern and repeats the fit until they agree, which finds the maximum of the likelihood of counts:
√y pulls a fit of few counts per point below the data. It also accepts data with a σ column, whose σ²/y is taken
as the size of one count. The output then has the deviance.

`excluded = [[20.0, 21.5], [35.2, 35.6]]` under `[data]` leaves out the points of these 2θ regions, both limits
included. They stay in the project, count nowhere, and come back when the region is taken out.

`smallest_d = 1.5` under `[data]` leaves the reflections with a spacing below 1.5 Å out of this pattern, and
`smallest_d = { name = 2.14 }` only those of that phase, satellites included. The cell given for the phase decides, so that
none comes or goes while the cell is refined. In the project it is the correction `smallest_spacing`.
A reflection beside an excluded region or an end of the data counts in the R values of its phase by the share of its profile
that was measured; `least_measured = 0.95` in `[data]` leaves those with a smaller share out of them and out of the lists of
reflections, those of a Le Bail fit included, while the fit keeps them.

The axis of a pattern of times of flight is the time in µs everywhere: excluded regions, bin width, nodes of the
background, plots and exports. A pattern of angles becomes one of times in one step, with the file and its detector bank:
"Load times of flight…" in the step Data, or `load_data` with `time_of_flight` by MCP. The phases with their parameters stay
except their scales; the radiation, instrument, background and excluded regions start anew. The bank is then the correction
`time_of_flight`, which also holds the shape of the peaks. Another `two_theta` in it leaves the calibration and the other
values of the bank as they are.

A pattern of an energy-dispersive X-ray detector is made the same way and has its axis in keV: "Load energies…", or `load_data`
with `energy_dispersive`, which needs only the angle of the detector. The spectrum of the beam and the absorption of the
specimen are then set in the correction `energy_dispersive`.

A list of integrated intensities is loaded with "Load a list of intensities…", or `load_data` with `intensity_list`. Its axis
is the place in the list, from 1. A G(r) is loaded with "Load G(r)…", or `load_data` with
`pair_distribution`; a new refinement starts from one too, if its name ends in `.gr` or it has the settings of PDFgetX before
its points. Both take Qmax, qdamp and qbroad from these, a new refinement the radiation too. A list, times, energies or a G(r) give way to angles with "Load data…" or `load_data`.

A PCR file with moments needs the table of magnetic form factors (see below): "Choose table…" in the window's form for a PCR file,
`magnetic_form_factors` in `import_model`. The form also asks how the sample was held and for its temperature where the file leaves
that open: `geometry` and `temperature` in `import_model`.

`hrpd params` lists every parameter by name. In `[parameters]` each one is fixed, free or tied:

```toml
[parameters]
"LaB6/*/uiso" = { min = 0.0, max = 0.05 }   # used when a stage frees it; `refine = true` frees it at once
"LaB6/B/x"    = { value = 0.1975, refine = true }
"pattern/X"   = 0.012                       # the value alone
"pattern/H_L" = { tie = "pattern/S_L" }     # one name, times `factor`, plus `offset`
"CaF2/F/occ"  = { tie = "2 * {CaF2/Ca/occ} - 1" }
```

`*` stands for any text. A parameter takes the entry under its own name, else the one under the longest
pattern that matches it; two matching patterns of equal length are an error. A formula has numbers,
`{names}`, `+ - * /` and parentheses, and its parameters may themselves be tied. `min` and `max` beside `tie`, or
`from 0 to 1` at the end of a formula with braces, keep what comes out within limits. A free parameter must start
within its bounds; one that ends on a bound is marked with that bound or condition and has no esd. Coordinates and cell
constants that the space group fixes are not parameters.

One that starts where the pattern has no slope in it, as March's r at 1 along [111] of a cubic phase, waits until
the others gain less than 1 % of χ² a step and then moves to the better side. If neither is better it stays, without an
esd, with a warning. If the iterations end first, a warning gives the value that fits better.

A refined `uiso` or `occ` stops at zero unless its own `min` is below zero, as in `"g/O2/uiso" = { min = -0.02 }`; what
is tied to it may then go below zero too. A value fixed below zero is calculated as it stands. U_ij have no limit. A
displacement or an occupancy that ends below zero is not physical, and the result says so. In the window, `from -0.02` in the column of
limits does the same; in `set_parameters`, `"min": -0.02`.

`anomalous = "table"` under `[[phase]]` adds f′ and f″ at every emission line, 0.103 to 4.133 Å, from
[EPDL2025](THIRD-PARTY-NOTICES.md). `anomalous = { Pb1 = [-4.0, 8.5] }` sets single atoms and takes the others
from the table; without the key both are zero. f′ contains the relativistic correction E_tot/mc²
(Kissel and Pratt 1990, the "3/5 Cromer-Liberman" value) and not the older 5/3 of it. Published
tables differ by up to 0.6 electrons for Pb and 0.3 for La even with the same correction. Chantler's (FFAST) is the
lowest of them near 8 keV: for Ce at 1.5405 Å it lies 0.18 below ours, and the dispersion integral of its own f″ lies
0.19 above its f′. The nuclear Thomson term −Z²m/M (−0.013 for Ce), which FFAST lists apart, is not in f′. A line within
1 % or 100 eV of an absorption edge prints a warning, a line on the edge or outside the table is an error.

The X-ray form factor is that of the ion a CIF names (`Pb2+`, `O2-`). An ion that is not in the table counts as the
neutral atom, with a warning. Neutrons see the nucleus alone. A CIF without atoms serves `hrpd lebail` only.
An atom of a CIF that cannot be read (an occupancy below zero, a coordinate that is no number, no label) is refused with
its values; none is left out. A displacement below zero is kept as it stands and named; refine it from zero or with a lower
limit of its own. What else the reader takes otherwise than it is written is said when the phase is added, when a
saved project is opened and with every result.

Wherever a CIF starts a phase, a structure file of SHELX (`.ins`, `.res`) does too: cell, `LATT`/`SYMM`, elements and atoms
are taken over, with `DFIX`, `DANG`, `SADI`, `SAME`, `SUMP`, `SIMU`, `ISOR`, `DELU` and `RIGU` as restraints, `EXYZ`, `EADP`, free variables, riding
hydrogen atoms and U as a multiple of another atom's as ties, and the groups of `AFIX` 6 and 9 as rigid bodies about their
first atom (`phase/C1_group/x`, `theta`, ...); a `[[body]]` with one of the atoms takes the place of such a group. `DELU`
keeps the directions of the bonds as they are in the file. A note names every other instruction. An entry for all of `phase/*/x` leaves
the ties of the file as they are, one with the name of a parameter replaces its tie.

A crystal file (`.cfl`) of the programs around FullProf (`Bond_Str`, `GLOpSAnn`) starts a phase too: cell, space group and atoms,
`DFIX` and `AFIX` as restraints, a molecule (`MOLEX`) as a rigid body whose Z-matrix can be refined. Occupancies are m/M times
the occupancy there and are turned back. The images a restraint names by the number of an operation are found by its
distance, as the order of the operations differs between versions of those programs; a note says when the coordinates of
the file do not settle one. `BVPARM` and `BVEL` come back as the options of `hrpd valences` and `hrpd valence-map`
that ask for the same.

A PCR file that looks for a structure or for moments in the list of one phase (`Cry` 2 or 3) becomes a project for `hrpd search`
too: what has a codeword moves within the limits of the file, the rest stays, with the cooling, cycles and seed of an
annealing. Random trials become an annealing within the same limits. With `Ipr` −1 or −2 the points of the profile come
along from the `.spr` file beside it. `hrpd rietveld` refines the same file from its values.

The other way, `hrpd pcr pbso4.toml --out pbso4.pcr` writes a project as a PCR file for FullProf, with the present
values, what is refined, ties and limits as codewords, and the names of our parameters as comments. Beside it come the
measured points and, where a phase needs one, its list of reflections. Powder patterns of one wavelength (or two lines)
are written, X-rays and neutrons, and those of times of flight, with any number of phases and patterns, Rietveld or Le
Bail, patterns over energies whose phases are all Le Bail phases (FullProf has no intensities of a structure there), and
lists of integrated intensities of crystals and powders with their domains, also in a white beam, and flipping ratios of
a crystal. Modulated phases are written with their generators, waves and crenels, for one to three incommensurate wave
vectors, all their satellites or a chosen set (a crenel only beside a single wave vector; at most four harmonics on an
atom with waves of its nucleus, six on one with moments alone), and turbostratic layers of nuclei with `LAYER_A`,
`LAYER_B` or `LAYER_C`. Moments are written with matrices or basis functions under the operators they obey, and
otherwise atom by atom; a phase with nuclei and moments becomes two phases of one cell and scale, in a list one phase of
both. The form factors, f′ and f″ and the scattering lengths are ours, so the curve is ours too. FullProf joins the
points of a table of form factors by straight lines; where these miss our curve by more than 0.1 % it is said. For
flipping ratios FullProf takes the ⟨j⟩ integrals from a table of its own; ours are written to `pbso4_form_factors.txt`,
which the converter takes with `--magnetic-form-factors`. FullProf turns a density by the operators of the group in the
axes of the density itself, so orbitals and multipoles are written along the axes of the crystal. What the file cannot
say is printed. Where the curve could differ by it, the file is read back, and the largest difference of the two curves
is told in % of the highest point, with Rwp of both. Up to 0.1 % the file is written with that note, above it only with
`--anyway`: a thin or transparent plate, a film, roughness by Suortti, extinction at one wavelength or of nuclei and
moments together, displacement modes, sizes and strains without a counterpart there.

FullProf has the height of a peak at each point and not the mean over a bin, so W (Sig-1 over times) of the file holds
the width of the bins as well, as a W refined in FullProf does. For peaks of Gaussian and Voigt form this holds to 0.1 %
up to bins of about a quarter of the FWHM; other shapes with long tails lose more. Of more than two lines of the
radiation two are written, with the mean wavelengths, the ratio and the mean width of those they stand for; the message
names them.

In the window it is "PCR file for FullProf…" in the menu "Export", which tells what the file lacks before it asks for a
name; for a client the tool `export` with the kind `pcr`.
What only changes a refinement, as restraints or the atoms of a rigid body, which are written free, is named and written.
A file that is there already with other contents, as after a refinement, is not written over.

A PCR file that calculates the list of a crystal (`Cry` 4) becomes a project without data. A note has the command of
`hrpd simulate-crystal` with the range of angles and, for flipping ratios, the orientation and the beam.

Atoms that a PCR file puts under some of the operators only (`In`, `Fin`) get the group of the operators they all share; the
images that it does not give become atoms of their own (`O_2`, ...), whose coordinates, occupancy and displacements are
tied to the first. FullProf multiplies one reflection by the number of its images under the whole group; here all of them
are calculated, so the intensities differ from it where the atoms do not have its symmetry.

A file of PowderCell (`.cel`) starts a phase with its cell, space group and atoms, each with its atomic number or its ion,
occupancy and B. Only the first setting of a group is read, as PowderCell counts the others in its own way; where a group
has two origins, the first is taken and named.

One that also says how `GLOpSAnn` is to look for its structure (`HKL-OBS`, `OPTIMIZE`, `VARY`, ...) becomes a project for
`hrpd search` by `hrpd-pcr convert one.cfl --out FOLDER`, by the import of a PCR file in the window or by `import_model`: list,
points of a profile (`PROFILE-OBS`), what moves within which limits, ties, `DFIX`, `AFIX`, `Damin`, `Coordination` and bond
valences as contacts with the weights of `OPTIMIZE` among them, the number of runs and cycles. Bond valences
need your own table as `bvparm.cif` beside the file. A torsion is taken over at 0° and 180° only, as the sign of others is
not settled. The Coulomb part of `bvs_coulomb` becomes the contact `repulsion` between ions of like charge. Notes name
what was left out.

One with the patterns and phases of a Pawley refinement (`PATTERN_`, `PHASE_`, `PAWLEY`, `COMMANDS`) becomes a project for
`hrpd lebail` in the same ways, with the data file that it names beside it: angles and times of flight, several patterns
and phases, profiles, the split one and that of Thompson, Cox and Hastings by angle also folded with that of the instrument (`IRF_`), backgrounds of Chebyshev
terms, a refined polynomial or points, with broad peaks, isotropic size and strain with their Gaussian and Lorentzian parts, sizes and strains that
depend on the direction (quadratic, platelet, needle, by rules with the sets of planes, axes and satellites, harmonics; quartic, along an axis, harmonics, another law in each pattern where the file says so), satellites of
up to three wave vectors with the operators of a superspace group, of one also with its symbol (`Pnma(0,0,g)0s0`), magnetic space groups (`SHUB` with a symbol of Belov, Neronova and
Smirnova or their number, a unified symbol or one of Opechowski and Guccione, or operators) and which of their reflections there are (magnetic and nuclear satellites too, where an operation reverses time and shifts the waves alone), single reflections, `Pawley_Region`, `Fixed_Intensities`, the restraint
of overlapping reflections, and `VARY`, `FIX`, `TIE`, `CONSTRAIN` and `LIMITS`. Components of wave vectors that
the superspace group ties to each other move together, where the program moves each by itself. Of the harmonics
of a size those of triclinic, monoclinic (unique axis b) and orthorhombic crystals are converted, turned at the starting
cell, and the first three of cubic ones; elsewhere only the constant. Those of a strain are converted except for classes
where the program does not widen by them (hexagonal, cubic) or by ones without the symmetry of the crystal; it refines
them all by one amount, `hrpd lebail` each by itself. `BCK_MIN` and `BCK_POSITIVE` become `least` of the
background. A shape of the instrument over times of flight is not converted; what is only left out needs
`--drop-unsupported`.

One of `MolPDF` with a measured G(r) (`PDFGETFILE`) becomes a project for `hrpd rietveld` in the same ways: several patterns of
X-rays and neutrons, phases with their fractions, `DELTAS`, `SPHSIZE`, `SHARPF` with its model, `VARY`, `FIX`,
`EQUAL`, `GVARY`, `GFIX`, and the distances and angles of `RESTR_FILE`. That program calculates G(r) a little differently, and
notes say where, so values refined there are a start and not the end. A supercell is left
out: the program makes the cell larger without filling it with atoms. `TFIX` is taken over at 0° and 180°, as the sign of other
torsions is not settled; a restraint of a `torsion` holds those.

`[specimen.capillary]` with `mu_r = 0.7` (radius times the packed powder's absorption coefficient, 0 to 20)
corrects the absorption in a capillary; every emission line gets the same value. It appears as `pattern/muR`,
fixed: over a limited range of angles the scale and the displacement parameters imitate it. `offset = true` adds
`pattern/offset_across` and `pattern/offset_along`, how far (mm) the capillary is off the axis at right angles to the beam,
towards the side where 2θ is counted, and along the beam. They move a line by (across cos 2θ − along sin 2θ) / `radius_mm`.
`[specimen.transmission]` and `[specimen.fixed_incidence]` take `offset = true` too.
For a plate that turns with the detector `radius_mm` alone adds `pattern/displacement` (mm), which moves a line by cos θ;
under a fixed beam and in transmission that law does not hold, and the offsets take its place.

`refine_wavelength = true` in `[instrument]` adds `pattern/wavelength`, that of the first line; the others and all widths
change in proportion, f′ and f″ stay. The lines give only the ratio of cell to wavelength, so a refinement that frees
both needs the cell of one phase fixed (a standard), or a second pattern of known wavelength with the same cell or with
lengths that are tied to it, also as sums.
`own_wavelength = true` under the second `[[instrument.line]]` or a later one adds `pattern/wavelength2` and so on: that
line keeps its own value while the first is refined, and one that stays fixed holds the cell too.

`own_widths = true` under the second `[[instrument.line]]` or a later one adds `pattern/U2`, `pattern/V2` and `pattern/W2`,
which add to U, V and W for that line. `own_ratio = true` adds `pattern/ratio2`: the intensity of that line over that of
the first, which starts from the ratio of the weights and is refined where the peaks of both lines are seen apart.

`[specimen.plate]` with `mu_per_cm = 50.0` (of the packed powder) and, unless it is opaque, `thickness_mm = 0.2`
adds `pattern/mu` and `pattern/thickness`: the thin plate's loss of intensity at high angles, and with
`radius_mm` under `[instrument]` the transparency. That is a shift and an asymmetric broadening, for which every
line is calculated in layers. A shift alone is wrong by 1 % of the peak height at 100 cm⁻¹, a radius of 217.5 mm
and a FWHM of 0.11°, by 19 % at 20 cm⁻¹, and by less than 0.1 % only above some 400 cm⁻¹. The plate must hold the whole
beam at the lowest angle. `roughness = [0.4, 0.1]` adds `pattern/roughness_p` and `pattern/roughness_q`, the loss at
low angles by Suortti (1972), (p + (1 − p) exp(−q/sin θ)) over its value at θ = 90°; `roughness = { c = 0.8, tau = 0.02 }` adds `pattern/roughness_c` and `pattern/roughness_tau`,
the loss c (τ/sin θ)(1 − τ/sin θ) by Pitschke, Hermann and Mattern (1993), whose constant P₀ goes into the scale
(times 1 − P₀) and c (divided by it). Without either the surface is smooth. `mu_r = 0.4` there multiplies the intensities of the
plate by the absorption of a capillary, `pattern/muR`, as FullProf does with `muR`: no property of a plate, but a file from there can have it.

A flat specimen can also be one of these, each the whole absorption of its pattern:

```toml
[specimen.fixed_incidence]                   # opaque, the beam fixed at 5° to the surface
incidence = 5
[specimen.transmission]                      # pattern/mu_t; the scattering vector stays in the plate,
mu_t = 0.5                                   # or with incidence = 80 the beam is fixed at 80° to it
[specimen.film]                              # single phases from the surface down: ZnO/mu_t, Si/mu_t
layers = [{ phase = "ZnO", mu_t = 0.2 }, { phase = "Si", mu_t = 3 }]
```

`[specimen.film]` takes both kinds of `roughness` too, `[specimen.fixed_incidence]` that of Suortti, where the mean of 1/sin α and
1/sin(2θ − α), α the angle of the beam to the surface, stands for 1/sin θ. FullProf ignores a roughness with either, and beside a slit that follows the angle.

`mu_t` counts attenuation lengths. These keys of `[instrument]` go with any of them: `variable_slit = true` for a slit that
keeps the illuminated length (sin θ), `overflow_below = 20` for a plate shorter than the beam below that 2θ,
`lorentz = "corrected"` for data already corrected for the Lorentz and polarization factors or `"in_plane"` for
1/sin 2θ, and `intensity_curve = { points = [[10, 1], [90, 0.9]] }`, a factor over 2θ, a time (µs) or an energy (keV), or with `polynomial = [c₁, c₂, …]`
or `maxwellian = [c₁, c₂, c₃, …]`, c₁ + c₂ exp(−c₃/x²)/x⁵ + c₄ exp(−c₅x²) + …. `mu_r = 0.4` under the second
`[[instrument.line]]` or a later one gives that line its own absorption in the capillary, as `pattern/muR2` and so on, and `mu_t` in the same place that in a plate in transmission, as `pattern/mu_t2`.
`mu_per_cm = 80.0` there gives it its own μ₂ in `[specimen.plate]`, as `pattern/mu2`: its transparency, and its intensity
times μ/μ₂ (1 − exp(−2μ₂t/sin θ)), t the thickness, for a line taken up more strongly comes from less powder. The `weight` of the
line is then that in the beam. Only the transparency and the
thickness of a thin plate set `pattern/mu2` apart from `pattern/ratio2`; fix one of them where neither shows.

The peak shape is that of Thompson, Cox and Hastings, with the axial divergence of `axial`. Under `[instrument]`,
`shape = { name = "pearson_vii", m = [2.0, 0, 0] }` takes another one; under `[[phase]]` it is that of one phase,
and `shapes.<phase> = { … }` under `[[pattern]]` that of one phase in one pattern. The values are starting values of
parameters `pattern/m`, or `<phase>/m` for a shape of the phase:

| `name` | keys and their defaults | parameters |
|---|---|---|
| `thompson_cox_hastings`, `gaussian`, `lorentzian` | | |
| `modified_lorentzian`, `intermediate_lorentzian` | (powers 2 and 3/2 of a Lorentzian) | |
| `pseudo_voigt` | `eta = [0.5, 0]` | `eta`, `eta_slope` (per degree 2θ) |
| `pearson_vii` | `m = [2, 0, 0]` | `m`, `m_1`, `m_2`: m + m_1/2θ + m_2/(2θ)², 0.5 to 100 |
| `split_pseudo_voigt` | `eta`, `eta_right = [0.5, 0]`, `wider = [0, 0, 0]` | also `eta_right`, `eta_right_slope`, `wider_U`, `wider_V`, `wider_W` |
| `triple_pseudo_voigt` | `eta`; `satellites` and `offset` have to be given | also `satellite_above`, `satellite_below`, `satellite_offset`: shares of the area at Δλ/λ = ± the offset |
| `numerical` | `angles` (2θ) and `table` have to be given | |

A rule in 2θ for a shape (`eta_slope`, `m_1`, …) holds within the data; lines beside them keep the shape of its end. In
the same way the intensities grow with a displacement below zero up to the end of the data and no further.

The Lorentzian share of the pseudo-Voigt shapes is refined between 0 and 1 first, and past that only from the minimum
found there: far outside, the fit has false minima. A share that ends outside is named in a warning.

`instrument` folds the shape of the sample with a fixed one of the instrument, and the widths in `pattern/U` to
`pattern/Y` are then those of the sample. One of the two is split, the other the same on both sides:

```toml
shape = { name = "split_pseudo_voigt", instrument = { U = 1e-3, V = -1e-3, W = 1e-3, X = 0.01, Y = 0 } }
# or
[instrument.shape]
name = "thompson_cox_hastings"
[instrument.shape.instrument]
left  = { U = 1e-3, V = -1e-3, W = 2e-3, eta = 0.6, eta_slope = 0 }
right = { U = 1e-3, V = -1e-3, W = 1e-3, eta = 0.2, eta_slope = 0 }
```

On a bank whose `pulse` is `symmetric` and over energies the same names go with d (Å) or E (keV) in place of 2θ:
`eta_slope`, `m_1`, `m_2` and `angles`; and `wider_U`, `wider_V`, `wider_W`, and U, V, W of a side, with d⁴, d², 1 or E², E, 1.
The `instrument` of a split shape is there given by `sigma0` to `gamma2`, with the units of the widths of the pattern. Asymmetry, axial divergence and the triple shape are for angles only. Beside the rise and decay of a pulse a
shape is refused.

The numbers have the units of `pattern/U` to `pattern/Y`: U, V and W give a variance (deg²), not the square of a FWHM.
Every key but `W`, and `eta` of a side, may be left out. Each side is taken apart into its Gaussian and its Lorentzian width (Thompson, Cox
and Hastings 1987), of which the squares and the widths themselves add up. That is within 1 % of the peak height of a
true convolution for a peak alike on both sides, and less exact the more they differ. The shares of a split sample stay between 0 and 1.

Each entry of the `table` of a numerical profile is a distance from the peak, in FWHM, and the height there at each of
the `angles`: `angles = [30, 90], table = [[-3, 0, 0], …, [0, 1, 0.98], …, [3, 0, 0]]`. The heights are brought to unit
area, and interpolated linearly between two angles. FullProf has the same in its `.shp` files, with a slope after each
height, which is left out here.

All but the split one take `asymmetry = [-0.05, 0, 0, 0]`, the parameters `asymmetry_1` to
`asymmetry_4` (Bérar and Baldinozzi 1993; the first is negative for a tail towards low angles), which act below
`asymmetry_below` (degrees 2θ, 180 without it). `axial` goes with `thompson_cox_hastings` and `pseudo_voigt` (FullProf's
peak shapes 7 and 12), with or without `asymmetry`, or with no `shape`, and acts on the phases that have none of their own and on those whose own `thompson_cox_hastings` or `pseudo_voigt`
has `axial = true`, so that phases with one divergence may differ in η; it is an error if no phase takes it. A phase whose shape has `axial = [0.02, 0.01]` has a divergence of its own, S/L and
H/L in the parameters `<phase>/S_L` and `<phase>/H_L`, with or without one of the pattern. With an asymmetry too, the asymmetry multiplies the axial profile, whose area then is not
exactly 1: `axial` and `asymmetry_1` describe nearly the same tail, so refine both only with sharp low-angle peaks.

`march = { direction = [0, 0, 1], r = 0.8 }` under `[[phase]]` adds March-Dollase preferred orientation as
`<phase>/march`. `direction` is the normal of the planes (h k l), and r describes the distribution of these normals
about the surface normal with `[specimen.plate]`, about the capillary axis with `[specimen.capillary]`. So r < 1
means platelets lying flat on a plate, while platelets along a capillary wall have r > 1. `axis = "scattering_vector"`
or `"spindle"` in `march` chooses the axis itself, whatever the specimen: FullProf always takes the scattering vector.
`axis = "beam"` is for a powder pressed along the beam, as in an anvil cell.

```toml
# several directions side by side: PbSO4/pole1, PbSO4/pole2, … and PbSO4/pole_share1, …
texture = { density = "march", parts = [{ direction = [0, 0, 1], coefficient = 0.8, share = 0.6 }], rest = { direction = [1, 0, 0], coefficient = 1.0 } }
oriented = [0, 0, 1]       # leaves only the reflections of these planes
```

What the shares leave belongs to `rest`, and without it lies at random. `density = "exponential"` takes G of exp(G α²) as
the coefficient, α in radians from the axis and G < 0 for platelets on a plate; it is divided by its mean over all
directions, so that it does not change the scale.

`reflection_factors = { name = "known.hkl" }` in `[data]` multiplies the intensities of single reflections of a phase, for a texture that was measured on its
own or any other known correction. Each line has h, k, l and the factor, and counts for all equivalents; the indices of a
satellite are not whole. `{ name = [[0, 0, 1, 0.8]] }` gives them in place. Reflections that are not in the
list keep their intensity, and a warning names them. `{ name = { list = "known.hkl", only_listed = true } }` leaves them out
of the pattern instead, and an extraction gives them nothing.

`turbostratic = { stacking = "c", layers = 15 }` is for layers that lie on each other at random, as in smectites (Ufer et
al. 2004). The cell of the phase is then 15 layer spacings long along c and holds the atoms of one layer, whose rods are
summed at the points l/15. Of the reflections 0 0 l only the orders of the spacing are left, as strong as in the ordered
crystal. Give the phase widths above the distance between two points of a rod, about λ/(c cos θ), or a longer cell;
otherwise the points show as ripples. `broadening = 2` in the table does that for each reflection off the axis: a
Gaussian width of its own, besides the others, whose FWHM is twice the distance to the next point of its rod. The scale and the weight fraction are those of one layer to a cell.

These keys of `[[phase]]` broaden, shift and weigh reflections by their direction:

```toml
strain = { start = 1e-3, mixing = 0.5 }      # Stephens (1999): PbSO4/s400, …, PbSO4/strain_mixing
correlated_strain = { components = [{ form = [1, 0, 0, 0, 0, 0], start = 1e-4 }], mixing = 0 }   # PbSO4/strain1
directed_strain = { parts = [{ law = { stretch = [1, 1, 0] }, start = 1e-3 }], mixing = 0 }   # PbSO4/strain_variance1
harmonic_strain = { start = 1e-3, order = 4, mixing = 0 }   # PbSO4/strain_0_0, …
size = { diameter = 500, mixing = 1.0 }      # Å, Scherrer constant 1: PbSO4/size_…, PbSO4/size_mixing
shifts = [{ cosine = [0, 0, 1] }, { form = 2 }]
texture_order = 6                            # spherical harmonics, PbSO4/texture_…; needs [specimen.…], or { order = 6, axis = "scattering_vector" }
extinction = { model = "empirical", start = 0.01 }   # PbSO4/extinction
becker_coppens = { part = "type_1", mosaic = 500, path = 1.5 }   # in its place: PbSO4/extinction_mosaic
b_overall = 0.0                              # Å², exp(−2B sin²θ/λ²): PbSO4/b_overall
own_shifts = true                            # PbSO4/zero + shift_cos_theta cos θ + shift_sin_2theta sin 2θ, degrees;
                                             # over times of flight or energies PbSO4/zero alone, µs or keV
own_shift_cos_2theta = true                  # the same + shift_cos_2theta cos 2θ
amplitudes = ["Q1"]                          # PbSO4/amplitude_Q1, an unknown for ties alone
```

`amplitudes` are for the modes of a distorted structure: with them positions, occupancies, displacements or moments are
refined as their values in the parent plus amplitude times component, each by a tie in `[parameters]`, as in
`"PbSO4/O1/x" = { tie = "0.32 + 0.7 * {PbSO4/amplitude_Q1}" }`. They are fixed at 0 until `[parameters]` says otherwise, are the
same for all patterns, and change nothing that is not tied to them.

`b_overall` comes on top of the displacements of the atoms, is one parameter for each pattern (`<pattern>/PbSO4/b_overall`
with several) and may be below zero. Refined together with the displacements of all atoms it is not determined: one of
them is held, as below.

Where the data do not determine a parameter apart from others, or step after step moves some of them far without a better
fit, one of them is held at its last sound value and the others converge. The result names it, without an esd, and what
it cannot be told apart from: `PbSO4/b_overall is held at 0.3, without an esd: the data do not determine it apart from …`.
Fix it, tie it or give it a restraint. The refinement ends as not converged only if nothing determined is left. Before it
ends as converged, the held parameters are tried once more together with the others: one with which the sum of the
weighted squares would fall by more than the reduced χ² (at least 1), the square of one esd, is refined again. One at a limit
or far from its start is held too, and named, if the fit hardly changes on the way back.

`mixing` is the Lorentzian share, `start` the strain Δd/d (rms) in every direction to start from. The variance of the
strain must not be negative in any direction, unless `<phase>/strain_mixing` is fixed at 0: then it adds to U, V and W
like any Gaussian width, only the total has to be positive at each reflection, and the result warns. `size` takes `shape = { harmonics = 4 }`
or `"quadratic"` for a size that depends on the direction, and `extra`, a list of `{ platelet = [0, 0, 1] }`,
`{ needle = [0, 0, 1] }` and `{ rule = { coefficients = [1, -1, 0], modulus = 3, remainder = 1 } }`. Shifts are
`cosine` and `sine` (of the angle to a lattice vector, in degrees 2θ, µs or keV), `rule` like the one of `extra`, or `form = 2` or 4, a
form of that degree in h k l. FullProf asks its rules of one of the equivalent reflections alone, the one it lists;
`{ listed = { coefficients = [0, 1, 0], modulus = 3, remainder = 1 } }` and `{ listed_form = [1, 1, 1, 0, 0, 0] }`, one value
times these multiples of h², k², l², kl, hl and hk (`<phase>/shift_form1`), do the same. Of several `listed` ones the first
that holds is the only one that counts, and one whose sum is 0 ends the search. `extra` takes rules of that kind too,
`{ listed = { coefficients = [0, 0, 1], modulus = 2, remainder = 1 } }`: the first that holds counts alone, even if its
`<phase>/size_rule1`, … is 0, while the sizes of several `rule` add up. With `signs = [1, 0, -1]` in it, h, k and l of that reflection
must have these signs as well, 0 for an index of 0. `"satellites"` among them stands for every
satellite of a modulated phase. They are refused where the choice of
FullProf is not known, as on rhombohedral axes. A satellite follows a rule if the main reflection that it is listed by does: the FullProf
manual gives its rules for h k l alone and says nothing of satellites. `texture_order` also works over times of
flight and energies, at the one angle of the bank or detector; FullProf stops there. With several patterns the strains, `size` and `shifts` can be those of one alone, in place of those of the phase:
`broadening.<phase> = { harmonic_strain = { start = 1e-3, order = 4, mixing = 0 } }` under `[[pattern]]`, where one strain replaces all
that the phase has. A fit with `texture_order` prints the texture index and the lowest density of the
distribution, with a warning if that is negative. Terms that act alike must not be free together: `strain` and Y,
`size` and X or an isotropic P.

`correlated_strain` takes the place of `strain` where fewer numbers than all of the Stephens coefficients describe the
strain, or where some are known. The variance of 1/d² is Σ Cᵢⱼ σᵢ σⱼ Qᵢ Qⱼ, and `form` is Q by its coefficients of h², k²,
l², kl, hl, hk: what 1/d² gains by one unit of the component, `[1, 0, 0, 0, 0, 0]` for the first coefficient of 1/d² and
`[2/a², 0, 0, 0, 0, 0]`, written as a number, for Δa/a at right angles. `<phase>/strain1`, `strain2`, … are the standard
deviations σ in units of 10⁻⁴, `<phase>/strain1_2`, … the correlations, 0 to start from. A value of a σ below 0 or of a
correlation outside -1 to 1 is an error, and a fit stops at these limits. Three correlations may each be within them and
still give a reflection a negative variance; that is an error too, and a fit stays where the variance is not negative.
The generalised strain parameters of a FullProf file, deviations and correlations of the lengths of the cell, are such
components, and its generalised size is `size` with the shape `"quadratic"`. Both work over 2θ and times of flight here; FullProf reads
the first without using them, and the second over times.

`directed_strain` adds up parts with a direction each. `<phase>/strain_variance1`, `strain_variance2`, … are variances of
Δd/d in units of 10⁻⁸, times the factor of the `law`: `{ stretch = [1, 1, 0] }`, a spread of the length
along a lattice vector, has cos⁴ φ of the angle φ to it, `{ cosine = [0, 0, 1] }` cos² φ, `"uniform"` 1. `"l4"`,
`"h2l2_k2l2"` and `"h2k2"` have l⁴, h²l² + k²l² and h²k² over N² with N = h² + k² + l², meant for LaNi₅ (Thompson, Reilly &
Hastings 1987): these may be below 0 as long as the sum of all parts is not, the others may not. Two more stand for the third part:
`"h2k2_k2l2"`, h²k² + k²l² over N², as the paper's eq. 14 prints it against its own derivation, and
`"h2k2_plus_k2l2_over_n2"`, h²k² + k²l²/N², as FullProf's strain model 9 has it.
Factors are means over the equivalent reflections, so that two diagonals the symmetry exchanges are one part.

`harmonic_strain` has the strain Δd/d (rms) itself as harmonics with the symmetry of the crystal up to the even `order`,
as `size` has 1/D: `<phase>/strain_0_0`, the mean, `strain_2_0`, … in units of 10⁻⁴. It must not be negative in any
direction. A phase takes one of `strain`, `correlated_strain`, `directed_strain` and `harmonic_strain`.

`single = [[1, 0, 1], [2, 0, -1]]` gives these reflections and their equivalents parameters of their own:
`<phase>/variance_1_0_1` (deg², Gaussian) and `<phase>/lorentzian_1_0_1` (FWHM in degrees), which add to the widths and
may be negative while the widths of the reflection in total are not, and `<phase>/shift_1_0_1` (degrees 2θ), up to 1°
either way. In a time-of-flight pattern the three are in µs², µs and µs, in an energy-dispersive one in keV², keV and
keV, and a positive shift is to the later time or the higher energy. A time-of-flight pattern has `<phase>/rise_1_0_1`
and `<phase>/fall_1_0_1` (1/µs) too, which add to the rates of the pulse; the sums must be positive. A phase whose `shape` is `pseudo_voigt` or
`split_pseudo_voigt` has `<phase>/fwhm_1_0_1` (degrees, µs or keV) and `<phase>/eta_1_0_1` too, which add to the FWHM
and to η, held between 0 and 1; with the split shape they are those of the low side, and `<phase>/fwhm_right_1_0_1` and
`<phase>/eta_right_1_0_1` those of the other. All show what a rule has to describe. A reflection that only the magnetic structure of the phase has can be one of them; patterns of
X-rays then go without it.

`extinction` divides |F|² by (1 + 0.001 X |F|² λ³ / sin 2θ)^½ with `model = "empirical"`. `model = "sabine"` is the
formula of T. M. Sabine, R. B. Von Dreele and J.-E. Jørgensen, *Acta Cryst.* A44 (1988) 374–379, for a powder whose crystallites all have one size.
Its parameter is D² (µm²), D the edge of a cube; for a sphere of diameter D it is (3D/4)², for a cylinder (8D/3π)².
It is for neutrons, or X-rays polarised perpendicular to the plane of diffraction; a fit with other X-rays says so.

`becker_coppens` is the extinction of P. J. Becker and P. Coppens, *Acta Cryst.* A30 (1974) 129–147 and 148–153, in a crystal of
spherical crystallites: |F|² is multiplied by y_p y_s. `part` says what there is: `primary` within the crystallites, `type_1`
secondary by their mosaic spread, `type_2` secondary by their size, or `both`: primary, and secondary of both causes. The parameters are the radius r of the
crystallites (`radius`, µm, `<phase>/extinction_radius`) and g of the mosaic spread (`mosaic`, 1/rad,
`<phase>/extinction_mosaic`); `path` is the mean way of a ray through the crystal in mm, one for all reflections, and stays
fixed. A part takes only the keys it needs: `mosaic` and `path`, `radius` and `path`, or for `primary` `radius` alone. The
definitions are those of the second paper: x_p = 3/2 (λ r |F| / V)² and x_s = λ³ |F|² T ψ / V², ψ being g / sin 2θ for type 1
and r / λ for type 2. `distribution` is that of the mosaic spread: `lorentzian`, the default, of a full width of 0.318 / g
radians, `gaussian`, of 0.626 / g, or `fresnel`. X-rays take the mean over both directions of polarization. The absorption must
be weak, and there is no anisotropic form.

`solution = "2026"`, the default, is the solution by T. Kittelmann, D. D. DiJulio, S. Xu and J. I. Márquez Damián, *Acta Cryst.* A82
(2026) 163–178, of the same equations, whose coefficients come from their repository
<https://github.com/tkittel/bc-extinction-paper>. `solution = "1974"` is the fit printed in 1974, which other programs use. Against the integral itself
it is off by up to 0.02 at 2θ = 0; at 180° by up to 0.04 for x ≤ 1, and beyond it by 0.12 at x = 3 and 0.28 at x = 10 for
primary extinction, for which its formula breaks down there. A fit with it names the reflections for which it is off by
more than 5 %.

`resolution = { file = "instrument.irf", res = 1 }` under `[instrument]` adds the widths of a resolution file to
those of the sample; `bank` counts from 0, and `wavelengths = [λ1, λ2]` says which lines two sets of constants are for.
With `time_of_flight` the file is one with `res = 5` (`back_to_back`, `ikeda_carpenter`, `symmetric` without rates) or `res = 6` (`crossover`). Its
constants add to the parameters of the same meaning (SIGMA to sigma2, sigma1, sigma0, GAMMA to gamma2, gamma1, gamma0,
ALFBE and ALFBT to the rates), and its lists of widths, rates and shifts are linear in d between their points and
constant beyond. sigma1 and the rates that the file gives start at 0 then and stand for what the sample adds; in a
project that has them already, set them to 0 after `load_resolution`. A beta0 or kappa of `ikeda_carpenter` that is 0 in the file
is none. The pattern keeps its own zero, difC, difA, difB and 2θ, and a fit that holds others than the file says so.
`calibration = true` beside `res` takes those of the file, unless `[parameters]` gives one, and `two_theta` and `dif_c` of
the bank may then be left out; in a project
`take_calibration` does, which names what it replaces and leaves refined values alone unless it is told to take them too.

`[background]`, or `[pattern.background]` with several patterns, comes on top of the polynomial of
`background_terms`: `points = [[2θ, height], …]` with `interpolation = "linear"` or `"spline"`, `distances = [1.6]` (Å) for
the Debye scattering of an amorphous part (over times of flight and energies too, with Q from the calibration of the bank as it is refined; over angles Q follows the zero shift and a refined wavelength, but not a displacement of the specimen), `file` for a measured one, and `filter = 400`, which takes from what the
fit leaves all waves longer than that many points. A converted `.pcr` has no less than a sixth of the points of the pattern there,
as in fp2k. `peaks = [{ position = 40, area = 500, fwhm = 8, eta = 0.5 }]` adds broad
pseudo-Voigt peaks, with `[low, high]` for a FWHM or η that differs between the sides; their parameters are
`pattern/background/position1`, `area1`, `fwhm1` and `eta1` (`fwhm_left1`, `fwhm_right1`, …), and so on for each peak.
`inverse = { at = 10, terms = 3 }` adds b₁ (10/2θ) + b₂ (10/2θ)² + b₃ (10/2θ)³ for a background that rises towards the beam;
`pattern/background/inverse1`, … are the heights of the terms at 2θ = `at`, and 1 there gives the B₁ to B₃ of FullProf's
background −3. `least = 0` keeps the background of a fit at this value or above at every point, whatever its parts; a warning says where it
rests there. With `filter` the filtered background is cut off at this value.
`find_points = 15`, in the place of `points` and with `background_terms` at 0, takes points found in the data, or with
`find_points = { points = 30, threshold = 0.05 }` those that stand above their neighbours by up to 5 % of the height of the
pattern instead of 2 %; the more it is, the more of a peak may pass for background.
`held = 3` leaves the refined parameters of the background where they start for the first three iterations of a fit, or until
the others have converged, so that a flexible background does not take what belongs to peaks that are not yet in place.

`own_widths = true` under `[[phase]]` adds `<phase>/U` to `<phase>/Y` to the widths of the pattern, for phases that
differ in size or strain, over energies `<phase>/sigma0` to `<phase>/gamma1`. In time of flight it adds `<phase>/sigma0` to `<phase>/gamma2`, the alpha, beta and kappa of the
pulse and, where the pattern has one, the absorption; all are 0 at first and add to those of the pattern. With widths of
every phase free, those of the pattern must be fixed.
`own_line_widths = [2]` adds `<phase>/U2`, `<phase>/V2` and `<phase>/W2`, for the second emission line of this phase
alone.

`anisotropic = ["*"]` (labels, `*` for any) refines displacement tensors as `<phase>/<site>/u11` to `u23`, in Å²
and kept to the site symmetry; a CIF that gives Uani or Bani does so by itself. A tensor that is not positive
definite is reported.

`symmetry = ["C", "-x,-y,-z", "x,-y,z+1/2"]` under `[[phase]]` gives the phase the smallest space group with these
operations and lattices in place of that of the CIF, for settings without a symbol. Any axes will do, such as those of
a primitive cell or with a mirror `z,y,x`: the first constants of the cell are then parameters and the others follow.

`intensities = { path = "h.int", amount = "area" }` under `[[phase]]` puts the reflections of a file in the place of its
atoms, so that only scale, cell and profile are refined: two title lines, then h k l multiplicity value. `amount` is
`"area"` (as extracted, corrections included), `"strength"` (multiplicity × |F|²), `"amplitude"` (|F|) or
`"reduced_amplitude"` (|F| of the primitive cell without the centre of symmetry). `intensities.<phase> = { … }` under
`[[pattern]]` does so for one phase in one pattern, each from its own file. A fit names the reflections
the file lacks; a mixture with such a phase has no weight fractions. A converted `.pcr` whose `Jbt` is 3 or −3 brings such a file along,
also one named by `FILE_HKL`; its space group then replaces that of the `.pcr`, and its cell too where the two are far apart, as in
FullProf.

`lebail = true` under `[[phase]]` lets `hrpd rietveld` take the intensities of this phase from the data and those of the
other phases from their structure: for an impurity whose cell is known and whose atoms are not. Its scale, atoms and
moments cannot be refined then, and the mixture has no weight fractions. The phase may have satellites or a magnetic
group; `moments = { atoms = [] }` gives a wave vector without moments, in this case for X-rays as well. Such a wave
vector is one of the centred lattice of the phase, unless `operations` give a centring translation another sign. With the wave
vector 0 and the `operations` of a magnetic group the reflections are those of both groups, each by its own extinctions, and the
list says which are magnetic and which are the sum of the two; `nuclear = false` leaves the magnetic ones alone.

`extraction` beside it, or in the file of `hrpd lebail`, says which of these intensities the data give, as the options of a
Pawley fit do: `extraction = { region = [20, 60], only = "satellites", held = "known.hkl", overlap = { within = 0.3, spread
= 1.4 } }`. Reflections outside `region` or not of the kind `only` (`"main"`, `"satellites"`, to which those of moments alone belong, or `"magnetic"`, also those at the place of a nuclear one; a kind that the phase cannot have is refused) keep
the area `held` for them, a list of `[h, k, l, area]` or a file with these on each line, and have none without one. What is in
`held` stays as it is everywhere. `listed = "take.hkl"`, a file with h, k and l on each line, or `listed = [[1, 0, 0]]`
takes only these reflections and their equivalents from the data, and a warning names those that the data do not have.
`start = "start.hkl"` or `start = [[3, 3, 3, 1.0], [5, 1, 1, 3.0]]` says where the division of overlaps begins, by areas or by
multiplicity × |F|² in any unit: reflections at one place, between which the data cannot tell, keep this ratio, and without it they
have equal areas. `overlap` restrains neighbours nearer than 0.3 FWHM to |F|² that differ by about 1.4 times
their mean, the spread that chance gives without a centre of symmetry; the data still overrule it. `overlap = { within = 0.1,
weight = 1.0 }` instead is the restraint of FullProf's Pawley program (`Overlap_Fraction`, `Restraint_Weight`): stiffer the
closer two reflections are, neighbours or not, and measured against what the data say of each. Its FWHM leaves out the size,
strain and own widths of the phase. What lies in `region` and what is near enough for `overlap` go by the refined cell: the
fit is repeated until they stay.

A phase of a neutron pattern can have a magnetic structure, whose intensity adds to the nuclear one with the same scale,
cell, positions, occupancies and displacements:

```toml
[phase.magnetic]                     # under its [[phase]]
waves = [[0.5, 0, 0.5]]              # propagation vectors k
operations = ["x,y,z,1", "-x,y+1/2,-z,-1"]  # with time reversal, or in superspace "x1,x2,x3,x4+1/2,1"; may be left out
# nuclear = false                    # magnetic reflections only

[[phase.magnetic.moments.atoms]]
name = "Mn"
site = "Mn1"                         # label in the CIF; image = "-x,-y,-z" for another atom of its orbit
form_factor = { table = "../data/magnetic-form-factors/magnetic_form_factors.json", ion = "Mn3+", c2 = 0.0 }  # ⟨j0⟩ + c2 ⟨j2⟩
moments = [{ real = [0, 0, 3.8], imaginary = [0, 0, 0] }]     # one for each k, in μ_B
```

A form factor of one's own is `form_factor = { table = [[0, 1], [0.05, 0.99], …], ion = "Mn3+" }`: pairs of sin θ/λ in Å⁻¹
and the value, with a natural cubic spline in (sin θ/λ)² through them; `ion` may be left out. The table has to reach every
magnetic reflection, else the calculation is refused. The field "ion" of the window takes it as
`Mn3+: table 0 1, 0.05 0.99, …`.

The CIF of a phase can be a magnetic one (`.mcif`, with a magnetic space group): cell, atoms, operations and moments come with it, in its
own cell and so with k = 0, or in the OG setting with the k that the file names. One with a magnetic superspace group and up to three
wave vectors gives `[phase.modulated]`: waves of moment, position, occupancy and displacement parameters, and crenels. It names no form factors: give them by atom, else they are 1 at every angle, which every
front end warns of when the file is read.

```toml
[[phase]]
name = "A"
cif = "a.mcif"
magnetic_form_factors = { Mn1 = { table = "magnetic_form_factors.json", ion = "Mn3+" } }   # in place of [phase.magnetic]
```

Files with two or more wave vectors, with sawtooth functions, Legendre polynomials or other functions than waves and crenels, or with
Cartesian or spherical components are refused.

A density that depends on the direction in the atom has `multipoles = { table = "…", ion = "Mn3+", orders = [2, 4] }`
beside `form_factor`, for an atom or a site of basis vectors: 1 + Σ C y with the harmonics y that the symmetry of the site
allows (mean square 1), whose form factor has iˡ C ⟨jₗ⟩ y(Q) added to it (Brown, International Tables C, 6.1.2). The orders
are 2, 4 and 6 and the coefficients are the parameters `<phase>/<name>/multipole_<l>_<m>`, from 0. On a cubic site the one
of order 4 is C = 0.4364 (5γ/2 − 1) with the share γ of the electrons in e_g (Weiss & Freeman, J. Phys. Chem. Solids 10
(1959) 147). The direction of the moment is the same in the whole atom. The moment of a modulated atom takes the same
settings; its density is the same all along the wave, under the symmetry that the site has at every x₄. FullProf has no
such density for a wave.

`multipoles` may also be a list, whose entries are such a table, `{ isotropic = { table = "…", ion = "Mn3+", orders = [2] } }`
for C ⟨jₗ⟩ without a direction (parameter `isotropic_<l>`), or `{ slater = { order = 3, power = 4, zeta = 8 } }` for
rⁿ exp(−ζr) in place of a table (Hansen & Coppens, Acta Cryst. A34 (1978) 909), with ζ in Å⁻¹ the parameter
`multipole_zeta_<l>`. Its order goes from 0, a second spherical part, to 6, odd ones included. Coefficients of order 0 count
in the moment: it is (1 + C) times the parameter.

In place of the table of an ion, `form_factor = { slater = { power = 4, zeta = 8 } }` is the density rⁿ exp(−ζr) with the
parameter `zeta`, and orbitals are the density of one electron, |Σ c R(r) y_m|², normalized:

```toml
form_factor = { orbitals = { degree = 2, radial = { hydrogen = { shell = 3, zeta = 8 } }, coefficients = [
  { m = 0, real = 1 }, { m = 2, real = 0.3, imaginary = 0.1 } ], axes = [[0, 0, 1], [1, 0, 0]] } }
```

`degree` is 1, 2 or 3; m > 0 has cos mφ, m < 0 sin |m|φ, so 0, 1, −1, 2, −2 of degree 2 are z², xz, yz, x²−y², xy. `axes`
are lattice vectors along z and towards x, or the labels of the atoms that they point to, `axes = ["O1", "O2"]`: the nearest O1, and
the nearest O2 more than 30° from the line of z; of several as near the first by the operations of the group, and
`axes = ["O1 x,y,z+1", "O2"]` names another one. The vectors are taken once from the positions given, and stay when the atoms
are refined. `radial` is `{ table = "…", ion = "…" }`, `{ hydrogen = { shell, zeta } }` with
ζ = Z/(n a₀), or `{ slater = { power, zeta } }`, R going as rⁿ exp(−ζr). `s = { radial = …, real = 0.2 }` mixes an s orbital
in. The first coefficient sets the scale; the others are the parameters `orbital_<m>`, `orbital_i_<m>` (only with
`imaginary`), `orbital_s`, `orbital_i_s`, `zeta` and `zeta_s`. The mean over the orientations that the symmetry of the site
makes of them counts. The window has fields for all of this below the ion of a moment: "density" for the function or the
orbitals, typed by their names (`z² 1, xz 0.5 0.1`), and "add function" for more in `multipoles`.

The moment in the cell at R is real · cos(2π k·R) + imaginary · sin(2π k·R), without a conjugate added or a factor of 2,
with components along unit vectors parallel to a, b and c. With `real = { size = 3.8, theta = 90, phi = 30 }`, or with
`form = "spherical"` (or `spherical = true`) beside `moments`, the parameters are the size and the angles in degrees instead:
`<phase>/<name>/size`, `theta` and `phi`, and `isize`, `itheta` and `iphi` of the imaginary part. x is along a, y in the
plane of a and b and z across it; θ is from z, φ from x towards y. So a size can be fixed and the angles of two atoms
tied. Where the operations leave an axis there is a size alone, negative for a moment against it, and where they leave a
plane one angle. An angle that means nothing, φ of a moment along z or both of a moment of size 0, stays where it is,
without an esd, and the fit says so; one that the powder does not tell, as φ in a uniaxial crystal, ends the fit as not
determined by the data.

`moments = [{ size = 3, isize = 2, theta = 60, phi = 30, chi = 0 }]`, or `form = "helix"` beside moments by components, is
a moment that goes round: the real part has the length `size`, the imaginary part `isize`, and the two stay at right
angles in the refinement. `theta` and `phi` are the angles of the axis across both, `chi` turns both about it; a negative
`isize` goes round the other way. Tie `isize` to `size` for a circular helix. There `chi` is only the phase of the wave: with
one atom, or the same one for all, keep it fixed. A moment whose parts are not at right angles is refused, and so is a
site whose operations leave neither all six components nor one plane for both parts. Beside a helix, a wave that is its
own opposite, as `[0, 0, 0]`, has the size, `theta` and `phi` of its one part: tied to the axis of the helix, they make a
cone. A cone of a `.pcr` file (`Jbt` 5) becomes that where its axis is refined; FullProf takes the same codewords, but its
steps did not reach a known axis in our trials. The search for moments (`hrpd search`) takes components or sizes and angles, not a helix.

By components, the parameters are `<phase>/<name>/mx` to `mz`, `ix` to `iz` (with `_2` for the
second k) and `<phase>/kx` to `kz`; only those that the operations leave free exist. In place of `atoms`, `modes` takes
basis vectors: `images`, and `modes = [{ amplitudes = […], real = 1 }]` with [re, im] of three components for each
image; their coefficients are `<phase>/<name>/c1` and `s1` for the imaginary part. The project file keeps the
coefficients of the form factor and the name of its ion, not the table. `magnetic_widths = true` under `[[phase]]` adds
`<phase>/magnetic_U`, `_W`, `_X`, `_Y` and `_shift` for the magnetic lines alone. `satellite_widths = true`, also with
`[phase.modulated]`, adds `<phase>/satellite_size1`, `…2`: 1000/D (Å⁻¹) of the length D over which a wave keeps its
phase, one for each k or for each harmonic, which broadens the satellites alone.
In the window and in `set_model` these are the corrections `magnetic_lines` and `satellite_size`.
`smallest_magnetic_d`, under `[data]` like `smallest_d`, leaves out only what the moments scatter below it, with
`[phase.magnetic]`; its correction is `smallest_magnetic_spacing`. With `[phase.modulated]`, `smallest_satellite_d` (the
correction `smallest_satellite_spacing`) leaves out only the satellites below it: 1/(2 s) for a limit s of sin θ/λ.

A magnetic refinement starts from a nuclear one whose scale, cell and widths have converged. The scale stays free: the
moment is measured against it. No table of magnetic form factors is shipped, because its licence is not settled;
`scripts/fetch-magnetic-form-factors.sh` fetches one to `data/magnetic-form-factors/`.

- **Window:** the step Phases has "Magnetic structure of …" under each phase of a neutron pattern. Enter k, then take a
  representation of an atom's site with "Use this representation", or give moments by atom. Choose the table of form
  factors and enter the ion: until then it is 1 at every angle and the moment
  comes out wrong, which the window says beside the field. "given by" changes an atom between components, size and
  angles, and helix at the moment that it has; its new parameters start fixed. Atoms that are tied to it change with it and get
  ties that say the same. Where no such ties exist, only this atom changes and a note names the ties that were lost.
  Free the coefficients in the step Atoms and refine.
  "Random moments" gives the atoms moments of random directions to start from, up to the size beside it; each click gives
  others.
- **Command line:** put `[phase.magnetic]` in the input and free the moments after the scale:

  ```toml
  [[stage]]
  free = ["A/scale", "pattern/background/*"]
  [[stage]]
  free = ["A/Mn/m*"]
  ```

  `hrpd params` lists the components that the operations leave free, `hrpd rietveld … --save fit.h5` keeps the result.
  `hrpd random-moments fit.h5 phase --size 4 --save start.json` gives the atoms random moments between a half of this
  size (μB) and all of it, others with another `--seed`. The refined parameters of the moments change, or where none is
  refined all that are not tied; atoms tied to others follow them.
- **MCP:** `representations` with `{ "atom": "Mn1", "k": [0, 0, 0.5] }` lists them. `set_model` takes one as
  `"magnetic": { "waves": [[0, 0, 0.5]], "moments": { "representations": [{ "site": "Mn1", "number": 1,
  "form_factor": { "table": "magnetic_form_factors.json", "ion": "Mn3+" }, "start": 2.0 }] } }`, with the table in the
  folder that the server was given. An atom takes `"form": "spherical"` or `"form": "helix"`, and a moment
  `{ "real": { "size": 3.8, "theta": 90, "phi": 30 } }` or `{ "size": 3, "isize": 2, "theta": 60 }`; another `form`
  (`"components"` for neither) in the structure that `list_models` shows keeps the moment and changes the atoms that are tied to it in the same way, with their ties. Then `set_parameters` with
  `"refine": true`, `refine` and `get_result`. `random_moments` with `{ "phase": "A", "size": 4, "seed": 2 }` gives a random
  start.

The numbers and phases follow a paper if you give what it has. A table of irreducible representations is a JSON file
`{ "operations": ["x,y,z", "-x,-y,-z"], "representations": [[[[1]], [[-1]]]] }`: the operations that keep k, and for each
representation a unitary matrix by rows for each of them, with `[real, imaginary]` for a complex number. The matrices have
to multiply as the operations do, with exp(2πi k·t) for a lattice translation t; those of a table with the other sign are
the complex conjugates. An input file of BasIreps (`.smb`) with a block `LITTLE_GROUP` does as well in its place; the
positions of its `SUBL` are given as below. The positions of the atom and its equivalents, in the order and the cells wanted, number the
sublattices; those left out come after them. The window has both above the list, MCP takes `irreps` (the file or its
content) and `sublattices` in `representations` and beside the `number` that `set_model` takes, and the command line
`--irreps own.json` and `--sublattices "0.9 0.8 0.7; 0.1 0.2 0.3"`.

`hrpd representations model.toml --atom Mn1 --wave 0,0,0.5` prints the same list. It starts with a table to print: for each
operation its symmetry element and the matrix of every representation. A number other than 0, ±1 and ±i has a letter
there, `a*` is its complex conjugate, and below stand the values, where possible as a formula such as exp(2πi/3) or
exp(2πi(kz/2)). MCP answers with the same as `elements`, `matrices` and `constants`, and the window has the matrices beside the
characters and "Copy the table" for all of them. With `--displacements`, `"displacements":
true` over MCP or the box in the window it has the basis vectors of shifts of the atoms, which are polar vectors, as for a
phonon or a structure that a wave of shifts distorts. Nothing is refined along them directly: MCP adds each as the
`position` wave that an atom of `modulated` takes, for a shift of 1 Å.

The part Result below the plot, `get_result` and `hrpd rietveld` name before the R values a site without a form factor, a moment that is
zero within its esd, one above that of the free ion by more than its esd, and coefficients correlated by more than 0.9.
For moments in waves the largest along the wave counts, or the largest that occurs if the wave is commensurate.
The free ion has g·J for 4f and 5f and 2S for 3d by Hund's rules, with the element and charge of the table's ion that the
form factor is of, or else those in the CIF; without a charge, or for another ion, nothing is compared. The files of a
sequence do not have these checks.

They also have the net moment of a phase whose moments have the period of the lattice: the sum over the cell in μB with its
components along a, b and c, for a structure given by its atoms the share of one general position of the magnetic group
(its asymmetric unit), and the magnetisation in kA/m. The esds take in the correlations and ties of the moments, not the
occupancies and the cell. A wave with another period leaves nothing over the crystal and is not listed.

Result and `get_result` also have the Bragg R of each phase, the unweighted misfit of its reflection intensities where the
data of overlapping lines are shared as the model has them; there is none for Le Bail. Beside it stand the same of F, those
of the nuclear and of the magnetic reflections, that of the magnetic ones without a nuclear one at their place, and the share
of the phase in the observed intensity. The reflection list tells by `magnetic` and `mixed` which is which. A list of
intensities has R(F²), wR(F²) and R(F) for its nuclear, magnetic and mixed observations instead. "More statistics" in the window and
`statistics` of `get_result` have R values without background and of the points that a reflection reaches, Durbin-Watson d with
the range that noise allows, for counts the deviance with the Akaike and Schwarz criteria (the latter with ln n of the n
points), and the effective number of reflections, where those that overlap count as one. A problem leads to what it names:
"Show" in the window opens the step of that parameter, and over MCP `show` holds it in the form that `point_at` takes.

- For moments in a phase of their own (`nuclear = false`), tie cell and scale to the nuclear phase; with a cell n times as
  large, its scale is that of the nuclear phase / n². Such a phase has no weight fraction and is not in X-ray patterns.
- Of an incommensurate wave the data do not determine the common phase angle: fix one component, such as `my` for a helix
  along c.
- `extinction` takes the nuclear and the magnetic |F|² at one place together, also for a list of a crystal that names the
  magnetic part of a wave k = 0 alone.

A phase can have waves of occupancy, position and moment along one vector k, or along two or three (below), in X-ray and neutron patterns; X-rays do not
see the moments. It has main reflections at h and satellites at h ± n k. `[phase.magnetic]` cannot stand beside it:

```toml
[phase.modulated]                    # under its [[phase]]
wave = [0, 0, 0.31]                  # k
period = { incommensurate = { order = 2 } }  # satellites up to n = 2; { commensurate = { phase = 0 } } for a fraction k
operations = ["-x1,1/2+x2,1/2-x3,-x4,1"]     # generators in superspace, the fifth item −1 with time reversal

[[phase.modulated.atoms]]
site = "Pb1"                         # label in the CIF; an atom left out has no waves
occupancy = [[0.1, 0]]               # [cosine, sine] for n = 1, 2, …, added to the occupancy
position = [{ cosine = [0.01, 0, 0], sine = [0.02, 0, 0] }]  # in parts of a, b, c, added to the position
displacement = [{ cosine = [0.002], sine = [0] }]  # Å², added to Uiso; u11, u22, u33, u23, u13, u12 for an anisotropic atom
crenel = { centre = 0.3, width = 0.7, position = [[0, 0.01, 0]], displacement = [[0.001]] }  # in place only for a part of the wave
[phase.modulated.atoms.moment]       # μ_B along unit vectors parallel to a, b and c
form_factor = { table = "magnetic_form_factors.json", ion = "Mn3+" }
mean = [0, 0, 0]
waves = [{ cosine = [3, 0, 0], sine = [0, -2, 0] }]
```

Every wave is cosine · cos(2π n x₄) + sine · sin(2π n x₄) with x₄ = k·r, where r is the average position of the atom in its
own cell, not the cell at R as in `[phase.magnetic]`: the same moments are there real + i · imaginary =
(cosine + i · sine) · exp(−2πi k·x), with x the atom's position in the cell. A commensurate wave has x₄ = k·r + `phase`, and
k is no parameter. Without x₄ the operations must be the space group of the CIF. The parameters are `<phase>/kx` to `kz`
and `<phase>/<atom>/occ_c1`, `occ_s1`, `x_c1`, `x_s1` and so on, `mx` to `mz` for the mean moment and `mx_c1`, `mx_s1` for
its waves; only those that the operations leave free exist. Without an operation that turns x₄ round, the data do not
determine where an incommensurate wave starts: fix one of its parts.

An incommensurate structure can have two or three wave vectors:

```toml
[phase.modulated]
wave = [0.23, 0.1, 0]
further_waves = [[-0.23, 0.1, 0]]    # one or two more
harmonics = [[1, 0], [0, 1], [1, 1]] # how often each vector is in harmonic 1, 2, …; without it each is there by itself
period = { incommensurate = { order = 2 } }  # satellites up to |m| + |n| = 2
operations = ["-x1,1/2+x2,1/2-x3,x5,x4,1"]  # two that the axis exchanges; x₅ = k₂·r, x₆ = k₃·r
```

Entry n of `occupancy`, `position`, `displacement` and the `waves` of a moment is then cosine · cos(2πX) + sine · sin(2πX)
with X the sum of x₄, x₅ and x₆ that entry n of `harmonics` counts. Where the operations exchange wave vectors, one of them
follows from the other and only its components are parameters; else those of the second and third are `<phase>/kx_2`, `kx_3`
and so on. An atom whose site exchanges two harmonics needs both of them, and they are refined as one. Reflection lists
number the satellites by the sum |m| + |n|, −1 being the opposite of 1. Such a phase cannot be commensurate.

`satellites = [[1, 0], [0, 1]]`, with one wave vector `[[1], [3]]`, leaves a pattern of the satellites up to `order` only
these, their opposites and those that the operations take them to. They keep their numbers.

Without `atoms`, for a phase with `lebail = true` or in the file of `hrpd lebail`, it gives the places of the satellites up
to `order` alone, less those that the `operations` forbid, and their intensities come from the data. With time reversal in
one of the `operations` those that only moments give are among them.

The waves of displacement parameters are `<phase>/<atom>/uiso_c1` or `u11_c1` and so on. An atom with a `crenel` is there
only for x₄ from `centre` − `width`/2 to `centre` + `width`/2, in periods, and its occupancy is that inside. Entry n of the
crenel's `position` and `displacement` is multiplied by the Legendre polynomial P_n(t), where t goes from −1 to 1 across the
crenel (Petříček, van der Lee and Evain, Acta Cryst. A51 (1995) 529). Its parameters are `crenel_centre`, `crenel_width`,
`x_l1`, `uiso_l1` and so on. In a commensurate structure centre and width are no parameters, as cells enter and leave the
crenel in steps. Where the symmetry of the site moves the crenel, the site is the mean over the operations that keep it: with x₄
reversed about 0 and a centre of 0.2 that is one atom of half the occupancy at 0.2 and one at −0.2, and where the two overlap they add
up. On the few centres that the symmetry leaves in place there is one crenel, and `crenel_centre` is no parameter.

With `further_waves` a crenel goes by x₄ too, or by the sum that its `along` counts, `along = [1, 1]` for x₄ + x₅: the atom is
there where that sum is within `centre` ± `width`/2, whatever the rest is. One of the numbers has to be 1 or −1. FullProf
stops at a crenel in a phase with several wave vectors.

Integrated intensities, of a single crystal or a powder, take the place of a pattern, alone or beside patterns:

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

The first fit has the σ of the data, and the weights follow the calculated intensities from then on, also when that first
fit does not converge; a fit that ends before they are used says so. A point or reflection that alone makes most of chi2
is named with its values in every result.

A pattern takes `shelx` too, without `c` and `e`.

Without `weighting` the weights are 1/σ²; `"common"` gives all the mean of the σ². A list with several phases has a number for each in
`weights = { NiO = 4 }`, by which they are multiplied after any other rule (`Rmua` of FullProf), and in
`min_over_sigma = { PbSO4 = 3, NiO = 0 }`; a sum of reflections has those of its last one. `weights` moves the balance of phases that share parameters, or that of a list and restraints. `"chi2"` multiplies the σ² by the
reduced χ² of the list itself, fit after fit until it settles (the rule that FullProf's manual has for `Rmuc`): of several lists and patterns, one that
the model fits badly counts less. For a list alone this changes the esds only. The result says by how much.
FullProf's own runs with it end where those with 1/σ² do, so a converted PCR leaves it off and says so. `shelx` also takes `c`, `d`, `e`
and `f` of WGHT. A σ of 0 is none: a list without any takes `weighting = "unit"`, and where others have one the
reflection is left out. `columns` may have the number of the domain after σ, or those of the phase and the domain. μR and the
polarization of a FullProf powder list are used, and are not to be given a second time. The output has R(F²), wR(F²) and
R(F) of each list. The wavelength is that of the file unless `[instrument]` has one.
X-ray intensities of a crystal are taken as corrected for polarization. A twin adds `<phase>/twin2`, `…3`, the shares of
the domains, the first being the rest; `hklf5` brings the domains itself, and FullProf's list of several phases
(`dim 3` on its second line) with `format = "fullprof"` the phases, in the order of the project, and their domains.
With `domain_scales` every domain but the first has instead a scale of its own, `<phase>/scale2`, `…3`, and `<phase>/scale` is
that of the first alone. Each is free, fixed or tied by itself, as `"g/scale3" = { tie = "2 * {g/scale2}" }`: for a domain
whose scale is known, or crystals measured one after the other in one list.
Magnetic domains, which differ in the moments alone, are given to the phase:
`magnetic_domains = [{ rotation = [[1, 0, 0], [0, -1, 0], [0, 0, -1]] }, { rotation = [[1, 0, 0], [0, 1, 0], [0, 0, 1]], conjugate = true }]`
has two after the first, with the shares `<phase>/domain2` and `<phase>/domain3`, the first being the rest. `rotation`, by rows for
coordinates, has to keep the cell and turns the moments; with `turns_atoms = true` the atoms turn too, the propagation
vector never. `conjugate` gives a helix its other sense. Where neither says it, as for a helix of several atoms
with basis vectors, each basis vector has `domains = […]` beside `amplitudes`, with an entry of the same form for every
further domain, and `{ amplitudes = 1 }` in `magnetic_domains` takes the first of them; the coefficients are shared.
What the nuclei scatter is the same in all, and extinction weakens every domain by its own intensity. In a list of a powder every line is the sum over the domains, each with its share.
A flipping ratio is the quotient of two such sums, one for each direction of the spins, and there the nuclei of a domain with
`turns_atoms` turn as well. FullProf reads shares beside flipping ratios and leaves them out, so a converted file has none:
write `magnetic_domains` yourself. Satellites take ratios too, which FullProf has none of: the nuclei give them nothing, and the
ratio is that of the handed part of the moments alone, so a sine wave has 1 everywhere and a helix tells its sense. A
satellite that falls on a reflection of the nuclei interferes with them and is refused; give such a wave as k = 0. A map of the moments (`hrpd density`) cannot be made from such ratios.
Ratios of twins, which FullProf does not have either, are quotients of the sums over the crystals. The field is the same for all of them and so
along other axes in each: the matrices of `twins` turn it, and where the file itself has the domains, `flipping` also takes
`twin_fields = [[0, 1, 0]]`, the field in the axes of domain 2, 3, ….
In a list of a powder the ratio is that of the powder line, once more our own and not of FullProf: the crystals lie at every angle about the
scattering vector, and in each of them the moments keep their place to the field, as in a saturated soft magnet. `angle = 60` in `flipping` is the
angle between the field and the scattering vector in degrees, 90 without it. Moments that the anisotropy holds to the axes of the crystal
do not follow this. The handed part of a helix cancels in a powder, so its satellites have the ratio 1. Extinction weakens the mean over the crystals.
FullProf's list of flipping ratios is read with `format = "fullprof"`. Its head has the wavelength and both polarizations,
and the field is the vertical of its UB matrix or, without one, the direction that gives the angles listed for the
reflections; a `flipping` of your own goes before them. `flipper` is the polarization with the flipper on over that with it
off, and may be above 1. The structure factors of the nuclei come from the atoms. With `partial`
those of the list (Nreal and Nimag) stand in their place, as in FullProf, and only the moments follow the model. FullProf means by them the
sum over a primitive cell, and in a centrosymmetric group half of it, in 10⁻¹² cm: `partial` is 10, times the lattice
points in the cell, times 2 with a centre of symmetry.
`white` is FullProf's file of a crystal in a white beam (Laue or time of flight): each reflection has its own wavelength,
which its extinction follows, and the number of its scale becomes the domain. It names no phases: with several, give
each its own list in its own `[[pattern]]`, with `phase` in `[pattern.data.intensities]` and `patterns` under the
`[[phase]]`. Its equivalents are not averaged. For `partial` it has the real and the imaginary part in two more columns
after the path, which FullProf does not read. It is refused for electrons and for X-rays with f′ and f″ from the table.
With `half_wavelength`, |F|² of 2h 2k 2l times the share is added to that of h k l, with its own extinction at half of the
wavelength of the reflection; the absorption column of a `white` file then counts for both. Flipping ratios add it to
both of their intensities, for neutrons of λ/2 that are as polarized as those of λ.
Equivalent reflections stay apart in the refinement; `hrpd reflections` writes their means.
`extinction` can then also be `model = "anisotropic"`, with `<phase>/extinction11` to `extinction23`. Beside patterns, a
phase's extinction acts on the lists only, its widths, strain, size and line shifts on the patterns only, and its texture
on patterns and powder lists.

`hrpd reduce crystal.hkl --format hklf4 --cell "5 6 7 90 90 90" --out merged.txt` merges the equivalents of a crystal
before a refinement, without a project. It prints the Laue classes that the cell allows with the R_int of each, R_int,
R_meas and R_sigma in shells of d, the reflection conditions that hold with the space groups that forbid the same, and
what disagrees with its equivalents. Without `--group` it takes the highest Laue class in which equivalents agree.
`--friedel-apart` keeps h k l from -h -k -l, `--transform` changes the axes, `--wave "0 0 0.31"` takes indices that are
not whole for satellites, `--twin` gives the law of a further domain, and `--reject 5` leaves out what is 5 σ or more from
its equivalents. For a rhombohedral lattice on hexagonal axes it counts what follows the obverse condition, the reverse one,
both and neither, and gives the share of a domain in the reverse setting for each of the two twin laws, with the χ² that
tells which one holds. The formats are those above, `sxd`, `denzo` (a `.x` file, of which
spots that go on in the next image are left out), `sca` (the merged list of Scalepack, with or without Friedel mates; one
written with `no merge original index` is read as `"(3i4,25x,2f8.0)"` with `--skip` for the lines before its reflections), `cif` (`_refln_` or `_diffrn_refln_`), `coll5` (.fsq and .col of the
ILL), `d3` and any Fortran format of h k l, the intensity and σ, `"(6x,3f7.3,2f10.2)"`; `--amplitudes` is for F. With
`--indices 4` `columns` and a Fortran format have h k l m, as Jana writes them, with m the order of the satellite of `--wave`;
for up to three waves there are as many orders. `d3` has the flipping ratios of D3 (.fli, .bpbres), of one temperature and
field in a file: merge them by a point group that leaves the field as it is, such as `2/m`, and give the merged list with
`flipping` to a refinement. The merged list is read back as `columns`. `--powder powder.int` writes multiplicity × F² of every line of a powder, which a
phase takes in the place of its atoms: `intensities = { path = "powder.int", amount = "strength" }`. Name the space group for it with
`--group`, and look at the shells for reflections that were not measured, for the pattern lacks them. An AI
client has `reduce_crystal_data`, and the window has Tools > Single-crystal data.

`--group` also takes the operations that generate a magnetic group or one of superspace, with semicolons between them, a magnetic
Hall symbol, or the symbols that `hrpd magnetic-group` and `hrpd superspace-groups` know: `--group "Pn'ma'"`, `--group 62.448`,
`--group "Pnma(0,0,g)ss0"` with a, b, g for α, β, γ. Those of superspace are in the axes of the tables, for one wave.
`--group "x,-y,z,-1; x+1/2,y+1/2,z,1; x,y,z+1/2,-1"` has 1 or -1 for the time as the last item: only what neither the nuclei
nor the moments may give is absent, and the list tells what comes from the nuclei alone, the moments alone and both, with
the mean I/σ of each. `--group "-x1,x2,x3,x4+1/2; -x1,-x2,-x3,-x4"` with `--wave "0 0 0.31"` has one more coordinate for each
wave: satellites are merged with their own conditions. `--order "2"` takes the satellites of that order and with them
those of other orders that the group turns into them; with two waves an order is two numbers, `--order "1 -1"`. Without `--order` it takes the orders that the file has. Both kinds of
operations go together, the time last. The waves must be ones that the operations take to themselves, their opposites or each
other.

`hrpd reciprocal-plane 0 0 1 --cell "5.411 5.411 5.411 90 90 90" --group "F m -3 m" --d-min 0.8 --out plane.svg` draws the plane
of the reciprocal lattice perpendicular to a direction u v w of the crystal, with dots for the nodes and crosses for those that the
group forbids, and prints how many there are, with the intensities and settings on it. `--level 1` takes the plane with h·u + k·v + l·w = 1, `--all-levels` the whole body, seen
from `--turn` and `--tilt`, and `--wave "0 0 0.31"` adds satellites. `--out` writes a picture (`.png`, `.bmp`, `.svg`, `.eps`, `.ps`) or the list as `.txt`.
`--in pbso4.toml --shown calculated` takes cell, group and waves of a phase, and draws F² as discs whose area goes with |F|;
`--shown observed` has the F² that a refinement shared out of the pattern, in which lines that overlap are not measured apart.
`--file crystal.hkl --format hklf4` has the measured intensities of a crystal. Equivalents of the group get the same disc, unless `--as-measured` is
given. To index a crystal, `--angles settings.txt --wavelength 1.5406` shows reflections as rings at the place their settings give, one in each line: ω χ φ with 2θ = 2ω,
or 2θ ω χ φ. With `--ub "0.2 0 0; 0 0.2 0; 0 0 0.1"`, the orientation matrix in 1/Å, the lattice is turned as the crystal is and each setting gets its h k l; without it
the rings are in the frame of the diffractometer. `--distance 150` tells how many mm a flat detector stands from the sample, facing it at 2θ: each line then begins
with the place of the reflection on it, x y ω χ φ or x y 2θ ω χ φ, in mm from its centre towards larger 2θ and up along the axis of ω. An AI client has `reciprocal_plane`, and the window has Tools > Reciprocal planes, where the body turns
with the mouse and the pointer reads the indices.

`hrpd twins --cell "3.84 3.89 11.7 90 90 90" --group "P m m m"` looks for the laws by which a crystal may twin: rotations
that bring its lattice, or one in `--index` (5) of its points, onto itself with a·a, a·b and so on within `--tolerance` (0.03)
of the lengths of both axes. It prints each law once for all that the symmetry of the crystal makes equal, with the axis and
angle, the obliquity of a twofold one, and the matrix for `--twin` and `twins`, which take h k l to the indices in the twin.
An AI client has `twin_laws`, and the window has Tools > Twin laws.
`hrpd twin-domains --ub "0.2 0 0; 0 0.2 0; 0 0 0.1" --ub "0 -0.2 0; 0.2 0 0; 0 0 0.1"` gives the law from the domains as they were found:
their UB matrices, the domain that the indices are of first, all on the same axes and in the same frame, UB taking h k l as a column. In
their place `--supercell` has a, b, c of each domain in the axes of a smaller cell that all share, and `--axes` with `--cell` the
directions of a, b, c of each in one frame. It prints the angle between the domains and how many reflections fall together.
`hrpd reduce` counts a reflection of a twin with the measured one if its indices are whole within `--tolerance`, or, with
`--overlap 0.5`, if it is within half a degree. `--domain-group "R -3 m"` beside a `--group` of lower symmetry leaves out what the space group of the
domains forbids in each of them, and yet merges only what `--group` makes equivalent. An AI client has `twin_domains`, and the window has it in Tools > Twin laws, "By the domains found".

`hrpd calculator` has small calculations without a project: `planes` (d, Q, 2θ, multiplicity and absence of reflections),
`convert` (one of d, 2θ, Q and sin θ/λ to the others, also to another wavelength), `angles` (planes and directions, `"(1 1 1)"
"[0 0 1]"`), `transform` (cell, indices and coordinates with other axes), `points` (distance, angle, torsion, and with `--group`
the shortest distance between equivalents), `positions`, `displacements`, `matrices`, `orientation`, `star`, `ions`, `radii`, `faces` and `file` (below), `matter` (density, F(000), absorption, μR and the neutron scattering length density
of a formula), `symmetry` and `molecule` (below) and `factors` (F of a CIF). `hrpd calculator matter CeO2 --units 4 --cell "5.411 5.411 5.411 90 90 90"
--wavelength 1.5406` is an example. The X-ray absorption is the photoelectric part, from f″: scattering, which adds more the
lighter the element and the shorter the wavelength, is not in it. The built-in tables have no neutron absorption;
`--neutron-absorption` takes it. An atom without a displacement in the CIF gets U = 0.005 Å² in `factors`, as in a phase, and a
warning names it. An AI client has `calculator`, and the window has Tools > Calculator; both also take the
phases of the project for `factors` and `positions`.

`hrpd calculator positions --cif sulfate.cif --along 0.9 O1 O2` gives the fractional coordinates of the atoms and those in Å in
axes at right angles, their centroid, and with `--along` the place at that many Å from the first towards the second: the
hydrogen of a donor O1 and its acceptor O2. In place of a label stands `"x y z"`, and `--cell` in place of the CIF; without
either all atoms of the CIF are listed. X is along a and Z along c*, as for rigid bodies, or with `--frame c` X along a* and Z
along c. `--cartesian` reads the numbers in Å in these axes. An atom stands where the CIF lists it: give the coordinates of an
acceptor that is an image by symmetry.

`hrpd calculator displacements --cell "5 6 7 90 100 90" "0.01 0.012 0.02 0 0.003 0"` gives U, B and β from any one of them, by
`--kind`, the equivalent U and B, and the axes of the ellipsoid with the r.m.s. displacement along each. Six values are
11 22 33 12 13 23, or with `--shelx` 11 22 33 23 13 12; a single number is isotropic and needs no cell.

`hrpd calculator matrices "P I" "b a -c"` multiplies matrices, the first on the left, and prints the determinant, the inverse and
the eigenvectors of the product. A matrix is written row by row, `1 0 0; 0 1/2 1/2; 0 -1/2 1/2`, or by a name, here and in
every option that takes one: `I` and `-I`, new axes as `a+b -b 1/2c`, or two lattices of `P A B C I F R_obv R_rev`, which take
the axes of the first to a cell of the second.

`hrpd calculator orientation "0 -0.2 0; 0.2 0 0; 0 0 0.1"` gives the cell, its volume and the axes a, b and c along those of the
diffractometer from a UB matrix, whose columns are a*, b* and c* (its rows with `--transposed`). `--multiplied-by` takes the
wavelength, or 2π, where the matrix holds it.

`hrpd calculator star "P m -3 m" "0 0 1/2"` lists the arms of the star of a propagation vector with an operation that leads to
each, whether −k is among them, and the operations of its little group. With `--cell` and `--wavelength` it adds d, Q and 2θ
of the satellite of 0 0 0.

`hrpd calculator ions Fe3+ Dy3+` prints the electron configuration of atoms and ions, the ground state by Hund's rules with S,
L, J and g, the ordered and effective moments of J and of the spin alone, and the spin of d⁴ to d⁷ in a strong octahedral field.
With more than one open shell it gives the configuration only.

`hrpd calculator radii radii.txt "Fe3+ 6 HS" O2-` looks up radii of ions in a table of your own, and adds those of two ions.
The table has a line for each radius, as `Fe3+ VI HS 0.65 0.79`: the ion, its coordination in either kind of numbers, a spin
state where there is one, the radius in Å, and a second one, as the crystal radius, if you have it. No table comes with hrpd.

`hrpd calculator faces --cell "5 5 8 90 90 90" --group "P 4/m m m" "1 0 0 0.05" "0 0 1 0.02"` takes faces of a crystal with their
distances in mm from a point inside, and prints the area of each, the volume, the surface, the longest and the least width, and the
radius of the sphere with the same volume. With `--group` a face stands for its whole form. `--file` reads the faces from a text,
one in a line, or from a CIF that lists them, which gives the cell too.

`hrpd calculator file crystal.p4p` prints what a file of another program says of a crystal: the cell with its σ, the wavelength and
the orientation from a `.p4p` of SAINT; the cell, wavelength, space group with its operations, formula, units in the cell and wave
vectors from an `.m50` of Jana; the cell, wavelength, space group and orientation from a `.x` of DENZO, for one image. It says so where the cell
of the orientation matrix is another than the one given, and where the operations are not those of the group with its usual axes
and origin. Records of further domains and faces in a `.p4p`, twin and composite matrices in an `.m50` are not read.

`hrpd calculator symmetry "P n m a"` prints the operations of a space group with their elements, and its Wyckoff positions. The
group may also be a number, a Hall symbol or operations from which the others come (`"-x,y+1/2,-z; -x,-y,-z"`), and `--axes
"a,-c,b;1/2,0,0"` takes it to other axes and another origin. `--point "0.02 1/4 0.99"` adds the site: its letter and symmetry,
what it leaves free of the position and of the β, and its orbit. `--subgroups 4` lists the maximal subgroups up to that index,
those that keep the translations and those that keep the rotations, with the axes and origin of each; `--subgroup 3` then takes
the third apart into its cosets, one for each domain, and says into which sites the orbit of the point falls. The subgroups are
computed, not looked up, up to the index 27: those that are equivalent only under a larger group are listed apart. There are no
supergroups, normalizers, Wyckoff sets or magnetic groups in it. The symbol of a site symmetry is that of the setting of the
tables that the output names.

`hrpd calculator molecule molecule.sdf` prints the Z-matrix of a molecule of an .xyz, .mol, .sdf, .pdb or .cif file, and the
torsions about bonds that are in no ring and not known to be double, with the number of atoms that each turns: these are what a
search has to vary. The atoms on one side of such a bond follow one torsion, the others are held to it, so that a change of it
turns the whole group. Where a file has several molecules they are listed, and `--which` takes one by number, name or formula. The
molecules of a CIF are completed by its symmetry; `--atoms S1,O1,O2,O3,O4` takes only these, as the sulfate of a salt. Bonds are
those of the .mol or .sdf file, otherwise all distances up to 0.45 Å (`--reach`) above the sum of the covalent radii.
Atoms whose bonds go on without end through a crystal are no molecule and are left out.
A library of fragments is a file of yours with several molecules, or a .txt, .res or .ins file with the `FRAG` … `FEND` blocks of
SHELXL, each between `<name>` and `</name>` as DSR writes them; none is supplied, and `.fpdb` is not read, as its layout is not
public.
`--first` sets the first atom, `--without-hydrogens` leaves the hydrogen out.
`hrpd calculator molecule molecule.sdf --body own --cell "6 7 8 90 105 90" --group "P 21/c" --cif own.cif` also prints the
molecule as a `[[body]]` of an input and writes the CIF of a crystal that holds it, with its first atom at a general place; for a
molecule of a CIF, `--body` without `--cell` gives the body where it stands in that structure.

`columns` may begin with the lines `wavelength 0.8` and, for each propagation vector, `wave 0 0 0.31`; the fourth column
is then the number of the wave, 0 for a main reflection. A negative domain says that its spot overlaps the
next line.

X-ray form factors come from the table of Waasmaier and Kirfel, by element and charge. `form_factors` under `[[phase]]`
sets them by atom: `O1 = { gaussians = { terms = [[a, b], …], constant = c } }` for f₀ = Σ a exp(−b s²) + c with
s = sin θ/λ (Å⁻¹), or `O1 = { table = [[s, f₀], …] }`, joined by a spline. f′ and f″ stay those of `anomalous`.
`form_factors.<phase> = { … }` under `[[pattern]]` holds for that phase in that pattern alone, in place of those of the phase; so does
`lengths.<phase> = { … }` for neutrons.

`radiation = "electron"` is for intensities of electron diffraction, scattered once (kinematical); it needs no
`polarization`. Neutral atoms scatter with the amplitudes of Lobato and Van Dyck (2014). What an ion differs by from the
atom, and a form factor given by hand, go in by the formula of Mott and Bethe, f = (Z − f₀)/(8π²a₀s²), and all of them
with the relativistic mass at the wavelength of the first line. Structure factors are in Å.

`shells = { C1 = { radius = 3.55, order = 10 } }` spreads an atom over a sphere about its site, as in a molecule that turns;
its occupancy is then the number of atoms on the sphere. `<phase>/C1/radius` can be refined, and with an `order` above 0 the
coefficients `shell_…` of those harmonics of the density up to it that the symmetry of the site allows. Their mean square
over the sphere is 1. It works for X-rays and neutrons, beside
moments and waves too; an atom with a moment of its own cannot be one. `C1 = { ball = { radius = 3.5 } }`,
`{ ellipsoid = { radii = [3, 4, 5], z = [0, 0, 1], x = [1, 0, 0] } }` and
`{ cylinder = { radii = [3, 4], length = 10, z = …, x = … } }` fill a body evenly instead: `radius_1` to `radius_3` are its
semi-axes and `z` and `x` the lattice vectors along its last axis and towards its first. `{ thinning_ball = { radius = 3.5 } }`
has a density that falls as (1 − r/radius)² from its centre. A body of lower symmetry than its
site lies in every way the site allows, in equal parts.

`faults` calculates a phase as layers that follow each other with given probabilities and shifts (stacking faults):

```toml
symmetry = ["x,y,z"]                    # that of a single layer
faults = { layers = [{ name = "A", atoms = ["C1"] }], transitions = [
  { from = "A", to = "A", shift = [0.333, 0.667, 1], spread = [0.01, 0.004] },
  { from = "A", to = "A", shift = [0.667, 0.333, 1], probability = 0.1 },
], count = { mean = 40 } }
```

The layers lie in the plane of a and b, the cell is that of one layer spacing, and the transition without a `probability`
takes the rest. `count` is `{ mean = n }`, `"infinite"` or `{ exactly = n }`; an exact number of more than about a hundred
layers is slow, and one that would take minutes is refused. `{ layers = ["A", "B", "A"] }` is a single stack in this order, whatever
the probabilities; where more than one transition leads from a layer to the next, `{ transitions = [1, 1, 2] }` gives their
numbers instead. The time of such an order grows as the square of its length: with a cell of one atom and six threads a step of a fit takes
1 s for 400 layers, 3 s for 800 and 15 s for 1600; one of more than a minute is refused. `<phase>/stacking_2_probability`, `…_x`, `…_y`, `…_z`,
`…_spread`, `…_spread_normal` and `<phase>/layers`, the mean, can be refined. `spread` is the mean square deviation (Å²) of the
shift from its value, of every layer on its own: along any direction in the plane, and normal to it. Six numbers in its place are
U11, U22, U33, U23, U13 and U12 of a deviation that differs with the direction, as those of an atom in a CIF, with the parameters
`<phase>/stacking_2_spread_11` to `…_12`; they are the Fats-Waller terms of the FAULTS program, and one below 0 along a direction is reported and counts as 0 there. Data may be angles, times of flight or
energies; the FAULTS program takes angles alone. Such a phase has a curve and no reflections, so what acts by reflection
(texture of other planes, extinction, size or strain by direction, extraction) is refused beside it.
The marks under the pattern are those of the cell of a layer. `average = { cycle = [1, 1, 1], group = "R -3 m" }` in `faults`
marks the reflections of the crystal of transitions that repeat for ever, whose cell follows the refined one, and
`average = { cell = [2.5, 2.5, 6.1, 90, 90, 120], group = "R -3 m" }` those of any other. The intensities do not depend on it.
`hrpd stack-layers project.json phase Mn --save new.json` makes such layers from a structure without faults. Each plane of Mn
along c becomes a layer with the atoms nearest to it, and one Mn of it is its origin; a label in place of the element takes the
planes of that atom alone. Layers with the same atoms are of one kind, and where such layers are not always followed in the same
way they are written as A1, A2 and so on. The phase then has the cell of one layer (c divided by their number) without symmetry,
and layers that follow each other as in the crystal, with its reflections as marks. Its curve stays the same within the accuracy of
the calculation for layers, and the probability of a fault is then yours to add. Atoms start fixed at the values of the structure. Phases
with moments, modulation, Le Bail or own intensities are refused, and restraints or ties on the atoms have to be taken away
first. Another stacking direction comes to c with `hrpd axes`. Over MCP this is `stack_layers`, and in the window the button Make
layers of Tools, Conventional cell.

`width = [120, 80]` in `faults` gives the layers mean widths (Å, weighted by volume) along a and in their plane normal to it, which
widens the rods in the plane of the layers; `<phase>/layer_width_a` and `…_b` can be refined. The size along the normal is `count`.
The correlation falls as exp(−2r/W) with the distance r, and a rod between the two directions has a width between
theirs. The picture of a plane below has the widths; the list along a rod has the intensity integrated across it, which they do not change. From a pattern made by the sum over the pairs of
atoms, with widths of 45 and 80 Å, they come back within 2 %.
`texture = { axis = "spindle", march = 0.8 }` in `faults` is for layers that lie flat (`march` below 1) or stand upright (above 1), as
the plates of a clay do: a March-Dollase density of the normals of the layers about the `"scattering_vector"`, that of a flat plate and
the one without an `axis`, or about the `"spindle"` of a capillary. Every point of a rod has the density of its own angle to the normal,
and `<phase>/layer_march` can be refined. Neither FullProf nor its FAULTS has this.

`hrpd layers draw faulted.toml --layers 60 --seed 2 --hold "11-20: A"` draws an order with these probabilities, the same for the same
seed, and prints the `count` that puts it into the input; a held piece keeps its order, and the layers around it follow the
probabilities given that. `hrpd layers rod faulted.toml 1 0 --from 0 --to 3 --out rod.txt` writes |F|² per layer along h k l with l of any
value, and `hrpd layers image faulted.toml --plane h0l --to 3 --out plane.png` a plane of reciprocal space (`h0l`, `0kl`, `hhl`, `h-hl`)
as electron diffraction shows it: the spots have the width `--width` (FWHM, Å⁻¹), and `--brightness` and `--decades` set the grey,
0 decades for a linear scale. The picture has the scattering factors of the pattern, one scattering and a flat Ewald sphere, so the places and shapes of spots
and streaks can be compared with a measured one and their strengths cannot. An infinite stack is calculated there as stacks of 100 layers
on average (`--layers`).

`hrpd layers structure faulted.toml --layers 60 --seed 2 --out stack.cif` writes a stack as a crystal of symmetry P 1 with
every atom of its layers, for a program that takes structures; `--cycle 1,2` writes the crystal of transitions that repeat for
ever instead (here ABAB…), in its smallest cell. With `.vesta` or `.fst` at the end of the name it is a drawing, of `--cells 3 3 2`
cells. A single stack is repeated with its whole length as the third axis, so the reflections of that crystal are points of the
rods of the stack.
A structure has at most 20 000 atoms.

The window has all of these under the layers of the phase, an AI client the tool `layers`.

A rigid body takes atoms of a phase and gives their coordinates; they stay fixed and are reported with the errors the body
gives them:

```toml
[[body]]
name = "so4"
atoms = ["S", "O1", "O2", "O3"]
centre = "S"                    # or [x, y, z]
along = "O1"                    # z of the body
beside = "O2"                   # x > 0 in the xz plane
form = "z_matrix"               # or "spherical", "cartesian"
tls = { t = [0.01, 0.01, 0.01, 0, 0, 0] }   # with l and s; needs no form
```

`tls` also takes `uiso = { O1 = 0.005 }`, an isotropic U (Å²) that single atoms have beside the motion of the body; it is added
to their U and is the parameter `<phase>/<body>/<atom>/uiso`. With one for every atom, the diagonal of T is not free beside them.

In place of `along` and `beside`, `cartesian`, `spherical` or `z_matrix = [{}, { distance = 1.5 }, { distance = 1.5,
angle = 109, to = [0] }, { distance = 1.5, angle = 109, torsion = 120, to = [0, 1, 2] }]` and `angles = [θ, φ, χ]` place the
atoms; an empty label is a point without one. The parameters are `<phase>/<body>/x|y|z|theta|phi|chi`,
`<phase>/<body>/<atom>/distance|angle|torsion|theta|phi|x|y|z` and `<phase>/<body>/t11…s32`, as far as the symmetry of the
centre leaves them free.

In the window a molecule becomes such a body from the picture of the structure: click an atom and "Whole molecule" takes all that the
drawn bonds lead to, Shift and click puts single atoms in or out. "Z-matrix" (also Tools > Fragment of a structure) then shows
distances, angles and the torsions about bonds outside rings, with the first atom chosen by itself or by you, and "Add to the model" makes
the rigid body with the atoms where they are. Images by symmetry are written with their operation, `O2 -x+1,y,z`; the fragment is moved to
where most of its atoms are those of the list, and an image is a point without an atom in the body. An AI client has `fragment`, and
`hrpd fragment pbso4.h5 S --whole --without-bonds Pb-O --body so4 --save with-so4.h5` the same on the command line: atoms by their
labels, an image as "O3 x,-y+1/2,z", what is printed as `[[body]]` goes into an input, and `--save` writes the project with the
body in it.

What is known beforehand goes in as further observations, each with its own uncertainty:

```toml
[[restraint]]
distance = ["S", "O3"]             # the image of O3 nearest to S at the starting values
target = 1.473
sigma = 0.01
[[restraint]]
angle = ["O1", "S", "O3 x,1/2-y,z"]   # at S, degrees; an operation picks the image
target = 109.5
sigma = 1.0
[[restraint]]
torsion = ["O1", "S", "O2", "Pb x,y,z"]   # about S–O2, degrees, positive clockwise; whole turns make no difference
target = 60.0
sigma = 5.0
[[restraint]]
difference = [["S", "O1"], ["S", "O2"]]   # the first distance less the second: SADI and SAME of SHELX
target = 0.0
sigma = 0.02
[[restraint]]
sum = [[1.0, "A/M1/occ"], [1.0, "A/N1/occ"]]
target = 1.0
sigma = 0.001
```

With more than one phase, `phase = "A"` says whose atoms they are. `moment = "Fe1"`, the name of a magnetic
atom, in place of a distance holds the size of its moment (μ_B). With a propagation
vector other than zeros and halves the size may change from cell to cell, and the root of its mean square over the cells is held: the
moment itself in a round helix, 1/√2 of the largest in a sine wave. FullProf holds the real part there, which
`real_part = "Fe1"` does, with `wave = 2` in the second wave. With basis vectors it is the size at the first image.
Of a modulated moment it is the root of the mean square over x₄, for a crenel over the part where the atom is, and in a
commensurate structure over the cells for the atom where the list has it; FullProf reads such a restraint and does not use it. The R
factors leave restraints out; the report prints each with its own χ². A Le Bail fit follows sums alone,
of the cell, the widths and what else it can refine. `restraints_by_chi2 = true` in `[model]` multiplies the weight of all
restraints by the reduced χ² of the patterns, as FullProf does and a converted `.pcr` asks for: in a fit with χ² = 9 they
hold three times as tightly. The fit is repeated until χ² and that weight agree. Without it they need weights with a scale, so
not `weighting = "unit"`.
`hrpd cif lab6.h5 --out lab6.cif` writes the structure of a phase as CIF, with esds after a fit; over MCP it is `export` of `cif`, in
the window Export. A phase that differs between the patterns needs `--pattern`. The file has the number of the space group, the volume
of the cell, the radiation, the wavelength and the R factors, with a block of its own for each of several patterns; Z and
the formula only where the CIF of the phase gives Z. No temperature is known here: add `_diffrn_ambient_temperature` yourself.
With `--out a.mcif`, or `path` in `.mcif`, it is a magnetic CIF: the cell after which the moments repeat, the operations with time reversal
that keep them, and one atom of each orbit. Atoms of one site that the moments tell apart are named `Mn1_1`, `Mn1_2`. The magnetic space
group is given by its operations, not by its number or symbol. Moments have esds only for k = 0 and components by atom. A wave that does not
repeat within 12 cells, and a modulated phase, are refused; `hrpd draw` writes some of their cells. The operations and moments are tested
against structures worked out by hand, and the file read back gives the same pattern. VESTA 3.5.8 read one of nine cells with its atoms
and moments.
With `--out a.ace` the structure goes to CaRIne, with `.cel` to PowderCell and with `.stin` to STRUCTURE TIDY, over MCP and in the window
by the same endings. These hold the cell, the group and the atoms, no moments and no tensors, and a modulated phase is refused. CaRIne
gets every atom of the cell with the charge its CIF gives and the covalent radius. PowderCell gets the number of the group where this
says all; another setting, or a group with two origins, goes out as `RGNR 1` with every atom of the cell. TIDY needs a setting of the
tables, a monoclinic one with the axis b, and others are refused. The layouts of CaRIne and PowderCell follow files and pages shown in public; neither program was run.
`hrpd archive lab6.h5 --out lab6-archive.cif --with items.cif` writes the whole refinement as one CIF for an archive or a journal, by the
names of the core and the powder dictionary of the IUCr: a block for each phase with its density, bonds and angles, and one for each
pattern with every point, its weight and curves, the reflections, the agreement and the weight fractions; one phase with one pattern
share a block. What counts as a bond is judged as in the picture of the structure: up to 1.15 times the sum of the covalent radii.
`--with` names a CIF with what is not known here, such as the authors, the temperature and the instrument: a block named like a
pattern or a phase goes to the block of that, any other to the first; an item with the value `?` is left out, and one that the refinement
already gives is refused. Moments and waves are left out with a remark, and so are flipping ratios and the points of a G(r),
for which these dictionaries have no names. Over MCP it is `export` of `archive`, with the further file in `items`, in the window Export.
`hrpd archive lab6.h5 --out lab6-report.html --with items.cif --picture lab6.svg` writes the same as a structure report for people:
tables of the crystal, the measurement, the refinement, the atoms, the distances and the angles, with the plot of each fit and the
number of points and reflections in place of their lists. The file stands alone, a picture given is put into it. An ending `.tex` gives
the report for LaTeX: the plots are drawn in it with TikZ, and it names the picture (PNG, JPEG or PDF), which stays beside it. The title and the
authors are those of `--with`. Over MCP the picture is `picture`, in the window it is chosen together with the CIF.
`hrpd draw lab6.h5 --out lab6.vesta --reach 3.1 --centre La --corners B` writes a phase for a program that draws it, with the moments as
arrows, bonds, and polyhedra around the centre: `.vesta`, `.fst` for FullProf Studio or `.mcif`, by the ending. The first and the last hold as many
cells as the waves need to repeat (`--cells 1 1 4` for others), the second holds the waves. `--arrows displacements` shows what the waves
of a modulated phase do to its atoms. `--envelopes` adds to `.fst` the ellipses that moments go round from cell to cell, which FullProf Studio
draws for atoms with one wave only; in the window it is a box beside that button. `--domain 2` draws the moments of that magnetic domain of the phase,
1 being the first; in the window it is the field "domain" above. Occupancies are averages over the waves. Over MCP it is `export` of `drawing`, in the window "Export a drawing…" under the polyhedra.
What symmetry lets the atoms do is drawn one part at a time, with the model as it is: `--amplitudes Q1` shows what this mode alone does,
from where all amplitudes are 0, and is drawn for 1 where the amplitude is 0. `--wave 0,0,0.5 --representation 2` shows the displacements of
one representation of a wave vector, numbered as `hrpd representations` does with `--displacements`, with the coefficient 1 for the first basis
vector of each orbit, or for `--atoms Pb --vectors 1,3`. Over MCP `structure` and `export` of `drawing` take it as `mode`. In the window
"Draw this representation" stands under the basis vectors, and the 3D view has a list of the amplitudes beside the name of the phase;
"Export these arrows…" writes the file.
`--map lab6.grd` lets VESTA open a map of `hrpd density` or `hrpd valence-map` with the structure; it lies in the folder of the
drawing, whose cell must be that of the map, so one cell is drawn, also of waves that need more. In the window it is the field "map".
Its surface lies halfway between the highest maximum that is at no atom and the lowest atom above that, and what it leaves out is printed.
`.sch` for SCHAKAL and `.dat` for STRUPLO or STRUVIR have every atom of the cells drawn in P 1, without occupancies and moments, which these
formats do not have; STRUPLO draws polyhedra with 4 or 6 corners and no bonds, so it needs `--centre`.
The files follow the published descriptions, for `.vesta` an unofficial one (vestacrystparser), and the tests read them back by those.
VESTA 3.5.8 read `.vesta` (atoms, ellipsoids, moments, bonds, polyhedra and the map), `.mcif`, the CIF of `hrpd cif` and `.grd`, and wrote
the same numbers back; how long it draws the arrows and at what height the surface was not looked at. `.fst` was not opened in FullProf Studio, nor `.sch` and `.dat` in their programs.
In the window "Structure" beside "Pattern" shows the phase in 3D: atoms as balls by element, bonds, the cell with its axes. It follows
every change and undo, and shows the best run of a search on request. While a refinement of the project runs, the pattern and the structure
show its latest step, and go back to the model if it is stopped or fails; drawing gets at most a twentieth of the time, so a short fit shows
only its end. While a series runs they go from file to file, each with its own data. Over MCP `plot` with the running `job` and `structure` with `running` show the same. A click on an atom gives its place and the distances around it. A bond is
drawn up to 1.15 times the sum of the covalent radii, between two metals only where the phase has no non-metal; "Longest bond" sets a
length instead, and each pair of elements in the list beside the view can be switched off. The list also has several cells, polyhedra
around the atoms of an element, the size of the balls or ellipsoids that hold an atom half of the time, and, where the phase has them,
moments with the envelopes of those that turn from cell to cell and the displacements of its waves. A place that atoms share is a ball
in sectors by occupancy, white where it is empty. "From … to …" draws any part of the crystal instead of whole cells, and the view can be
turned to a direction [uvw] or to the normal of the planes (hkl). "Surface of" draws the last Fourier or bond valence map as surfaces of
one value: yellow at the level and blue at the same level below 0, green for a bond valence map. The balls have 0.35 of their size beside it
unless you chose one, so that they do not hide it.
"Save picture…" writes what is seen in twice the size on white, as `.png` or `.bmp`. Over MCP it is `structure`, and `export` of `picture` writes the file; both
give a picture only from a server that runs in the window. `hrpd-gui picture model.toml model.png` writes it without a window, with the same
renderer, also of a CIF. Its options are named after the list beside the view, as in
`hrpd-gui picture lab6.h5 lab6.png --plane 1,1,0 --cells 2 2 1 --without-bonds La-B --surface difference --level 0.4`, and `hrpd-gui picture --help`
lists them: the eye along an axis or a direction, polyhedra, ellipsoids, arrows, the surface of a map in a file, and one mode as for `hrpd draw`.
It needs a graphics card or a driver that stands in for one.
`hrpd geometry lab6.h5 --reach 2.5` lists distances and angles, with esds after a fit. A CIF does in place of a project or an input,
`hrpd geometry pbso4.cif`, as it does for `restraints`, `polyhedra`, `valences`, `charges`, `valence-map`, `draw` and `groups`. Without a fit the
esds come from those of the cell and the positions in the CIF, taken as independent since a CIF has no correlations; a phase
whose cell, positions or occupancies are no longer those of its CIF has none. In the window "Open…" takes a CIF, over MCP `open_project`; the
instrument is then a stand-in, neutrons of 1 Å, until you set another.
`hrpd restraints lab6.h5 --reach 2.1 --distances 0.02 --angles 2` writes the same as `[[restraint]]` entries, each to its present
value with these σ (0 leaves a kind out): one for all that symmetry makes the same, none for those that no position changes. Put the values you know
from elsewhere in their place. Over MCP `geometry` gives them with `sigma_distances` and `sigma_angles`; in the window "Restrain
to the present values" adds them to the model.
`hrpd polyhedra pbso4.h5 --centre S --corners O --reach 2.2` gives the coordination polyhedron of each such atom: the volume of the
convex hull and the mean distance with their esds, the effective distance (N/Σd⁻³)^⅓, the distortion ⟨((d − d̄)/d̄)²⟩, how far the atom is from the middle of its corners, and for
tetrahedra and octahedra the quadratic elongation and the variance of the angles; then the shortest, mean and longest distance of each pair of
elements, and with `--step 0.05` how many distances of the cell lie in each interval of that many Å. Over MCP it is `polyhedra`, in the window below the distances. `--shape sulfur.dat` writes the polyhedra as input of the
program SHAPE 2.1 too, by its manual, to be compared there with up to 12 ideal ones; all must have the same number of corners. Over MCP it is
`export` of `shape`, in the window "Export for SHAPE…". The file was not opened in SHAPE.
`hrpd valences pbso4.h5 --charges Pb=2,S=6,O=-2 --table bvparm.cif` gives the bond valence sum of every atom, s = exp((r0 − d)/b) over
the bonds to `--reach` (4.5 Å), with the esd of the distances, and the global instability index in four forms: the root mean square of
sum − charge over the atoms of the cell (the usual one) and over those of the list, and the mean of |sum − charge| and of its share of the charge. `--charges` is for atoms
whose charge the CIF does not give; `--pair "Pb2+ O2- 2.112 0.37"` gives r0 and b by hand and goes before the table. No table
comes with the program: the one of the IUCr (`bvparm*.cif`) may be passed on for non-profit purposes only, so name your own copy of
it. The table may also be a text of your own with a line for each ion, its softness (1/eV), its radius (Å) and for a cation the usual number of
bonds, as in `Li+ 0.1 0.59 4` and `O2- 0.2 1.4`, and lines such as `Na+ O2- 1.7 0.4` for pairs that are known, which go first. For the other
pairs b follows from the difference of the softnesses by the polynomials of softBV (Chen and Adams, 2017) and r0 from the sum of the radii, a bond of
that length having its share of the charge. The polynomials were fitted to cations of the main groups, and a pair whose softnesses differ by
less than −0.05 or more than 0.3 gets no parameters. Over MCP it is `bond_valences`, in the window "Distances, angles and bond valences" of the model.
`hrpd charges pbso4.h5` finds what `--charges` needs: of the common charges of the elements those that make the cell neutral, where the sign of
S, N, P, C, H and the like follows from the atoms bonded to them, so that S has 6+ in a sulphate, 2− in a sulphide and 1− in the pairs of pyrite. The
likeliest come first, and with `--pair` or `--table` the one with the least instability index; `--charges Fe=3` fixes what you know, and the charges of the
CIF are kept. Every atom gets one whole charge, so mixed valence on one site is not found; where nothing is neutral, as with atoms left out of the CIF, the line
says what remains. The last line guesses which ion may move, by its element alone. Over MCP it is `charges`, in the window "Find the charges", where "Take" fills
in the charges and the ion of the map.
`hrpd valence-map li2o.h5 --ion Li+ --charges Li=1,O=-2 --pair "Li+ O2- 1.17 0.52"` takes the atoms of that ion out and gives |sum − charge| for one
ion at every place of the cell: the share of the cell near the minimum, and how far above the minimum a way without end first
opens along a, b and c and in one, two and three directions (percolation). With `--well "O2- 2.07"`, the distance of the lowest energy,
it is an energy in eV instead, with a list of its minima: Morse potentials of the bonds and a repulsion of like charges, for which it needs `--radii` and
`--screening` (Adams and Rao, 2011). `--energy` takes distances and radii that you do not give from the ions of such a table. `--out map.ccp4` writes the map, `--out map.grd` the same for VESTA, `--out map.txt` the list. The crystal is rigid in it, so
the heights serve to compare structures and are no measured activation energies. No parameters come with the program. Over MCP it is
`valence_map`, in the window below the sums.
`hrpd survey PbSO4.cif Li2O.cif --table bvparm.cif` puts many structures side by side, each as its CIF has it and without a project: the charges
as `charges` finds them, what they leave in the cell, the instability index in three forms, and with `--map` the same map for each, of the ion that
may move or of the one that `--ion Li+` names, with the share and the volume of the cell that is open to it and how far it has to rise along a, b and c and
in all directions. A summary follows with the least index and the lowest ways; a file that cannot be used, a pair without parameters or a charge
that remains is said by name and does not stop the rest. `--out survey.csv` writes a table for a spreadsheet. The options for charges, pairs and energies
are those above and hold for every file. Over MCP it is `survey_structures`, a job, in the window "Many structures" below the map.
`hrpd correlations lab6.h5 --above 0.5` lists the pairs of refined parameters that go together, `--matrix` the whole matrix;
over MCP it is `correlations`, in the window "Correlations" of the Result and Export.
`hrpd reflections lab6.h5 --out lab6.cif` lists the reflections of every phase in the range of the data (those centred outside, which a Le Bail fit takes along, are left out) with d, position, width, |F|² observed and
calculated and the real and imaginary part of F; as a table, or as a CIF by the name of the file. The observed values
are Rietveld's partition of the data by the model. Their esd comes from the σ of the data alone, with the model, its
background and the shares taken as exact, so it is too small where reflections overlap; there is none for data without σ
that are weighted equally. The size λ/(β cos θ) and the strain β/(4 tan θ) come from the integral
breadths β that the size and strain models give this reflection, or X/cos θ and U, Y once a resolution file has the widths
of the instrument (V and W must be 0 then). A phase of a Le Bail fit has observed values only, |F|² up to its scale. Over
MCP it is `reflections`, in the window Export ▸ Reflections, and Tools ▸ Reflections shows
them on the screen: a click on one leads to its place in the curves. The last columns are the FWHM of the Gaussian and the Lorentzian part
of every peak, of its low and its high side, as the `.wid` file of FullProf's Pawley program has them.
`--out lab6.mstf` writes the reflections from moments with their magnetic structure factor ∫ M(r) exp(2πi q·r) dr of one cell and
the magnetic interaction vector, its part across q, both complex in μB along unit vectors parallel to a, b and c; those of a
modulated structure have none here. In the list of a crystal every magnetic domain has a line of its own, with its number and share at the end.
Of a list of integrated intensities of a crystal it gives the means over equivalent reflections instead, as a table or with `--out merged.int`
as a list to load again: by the magnetic group for satellites and wherever moments add to the main reflections, by the space group else.
Mates h k l and −h −k −l are merged for satellites, and for main reflections where the group has the inversion. What the model forbids is left out
and counted, with its mean I/σ. Reflections of a modulated phase, sums of reflections and flipping ratios are not merged.
In the window it is Export ▸ Merged reflections.
Of a phase of a Le Bail fit `--out lab6.int` writes a list of the powder: reflections nearer to the next one than 0.7 of their
mean width in one sum, with the esd that the fit gives the sum, from the lowest angle up. It is the
`_cltr.int` of FullProf (Jvi = 11), which its annealing and `intensities` of `[search]` read. Sums that another phase shares are left out, and
satellites are refused. Patterns by time of flight or energy get a wavelength that puts the last reflection at 60°. In the
window it is Export ▸ Overlapping intensities.
`--out lab6.inflip` writes the observed |F|² instead as an input of Superflip, which finds a density by charge flipping and needs
no phases, so it suits a Le Bail fit; `--out lab6.edma` one of EDMA, which looks for the atoms in the result. The atoms of
the phase, where it has any, give the composition. `--phase` chooses among several, and moments are left out. Both follow the
manuals of the programs and are read back by these in the tests; neither was opened in the programs.
`--out lab6.hkl` and `--out lab6.ins` write |F|² with its esd (`HKLF 4`, on a scale of its own) and the crystal as SHELXS reads them, with `TREF` for
direct methods; from a powder pattern without the reflections that have less than half of their profile in the data, or from the merged
list of a crystal. What is in the cell comes from the atoms, or without any from the formula and Z of the CIF; for neutrons every
scattering length stands in its own `SFAC`, with an absorption cross-section of 0. A lattice that `LATT` does not have and inversion centres of which none is at the origin
are refused. SHELXS itself has not read them.
`--out lab6.sir` writes the crystal for SIR97, which reads the reflections of `lab6.hkl` beside it, by the public pages and examples of
the SIR programs. The group goes by its symbol, as before 1992, so it has to be a setting of the tables, a monoclinic one with the axis
b. Data of neutrons or electrons are marked by a word that the manual of Sir2019 has; the older programs may not know it, and lengths of
your own are not passed on. SIR97 itself has not read the file.
`--out lab6.cdr` and `--out lab6.pow` write the crystal and the intensities of a pattern by angle for XLENS, direct methods for
powders, by its manual. Reflections that overlap, as in the .int file, are one group: the first has NGRUP 1 and the others 0, and all
have the square root of the group's Σ m|F|², on a scale of its own. The strongest scatterer comes first, with −1 for deuterium and −5 for
boron 11 in neutron data. FullProf (Jvi = 12) writes another .pow: the sum without the root, groups numbered 1, 2, 2, 3 …
and no width. `--fullprof-pow` writes that one, for those who have fed XLENS with it, on a scale of its own too. XLENS itself has read
neither.
`hrpd simulate model.toml --out made.xye --seed 1 --counts 10000` writes data as a counter would give them for the model: the
calculated pattern with Poisson noise, 10000 counts expected at its highest point; without `--counts` the calculated
intensities are the counts. The data keep the scale of the model, and σ is that of the expected counts, so that a refinement
of the same model gives χ² near 1; where under one count is expected σ is that of one count, and χ² is lower. The same seed
gives the same data. `--from`, `--to` and `--step` set the points, and `[data]` may then be left out. Over MCP it is
`export` of `simulated`, in the window Tools ▸ Simulated data; both open an input without `[data]` or start one from CIF
files alone, to simulate from given steps.
`hrpd simulate-crystal model.toml --out made.hkl --from 5 --to 60` writes every reflection that a single crystal of a phase
has between two angles, equivalents and satellites each for itself, as a list for `[data.intensities]` with
`format = "columns"`; the values are F² of the cell, at a scale of 1, with extinction; an anisotropic one and magnetic domains
count too, though a powder pattern refuses both. `--wavelength` takes another than
the pattern's, and `--phase` chooses among several. With `--counts 10000` for the strongest the values have Poisson noise
and σ, else σ is 0, which needs `weighting = "unit"`.
`--field 0,0,1` with `--polarization` and `--flipper` writes flipping ratios instead, of satellites too, for a field along a, b, c, and
`--orientation` with the nine numbers of UB, by rows and in Å⁻¹ without 2π, takes the field along the vertical third axis;
with `--counts` the ratios of fewer than 10 expected counts are left out. Setting angles are not written. Over MCP it is
`export` of `simulated_crystal`, in the window the second part of Tools ▸ Simulated data.
`hrpd anomalous-difference joint.h5 --pattern edge --reference far --out difference.txt` says what resonant scattering changes
in a pattern near an absorption edge, from a joint fit with a second X-ray pattern away from it. `without_resonance` is the
pattern with the f′ and f″ that the model has in the second, and both the data and the model less it are written. The
`reduced` columns need no model for the second: from the data of both, and from both calculated patterns, the background and
the Lorentz-polarization factor are taken off, the first is scaled to the same integral over the common 1/d, and the second
is subtracted, interpolated to the same 1/d; the esd is that of the counts of both, with the scale taken as exact. Peaks of
unlike widths leave a wave at the place of each. Other wavelengths of a line are left in, so it is meant for
monochromatic data. Over MCP it is `export` of `anomalous_difference`, in the window Export ▸ Resonance in … against ….
`hrpd density lab6.h5` lists the peaks and holes of the difference map Fo − Fc of a phase, with the height, the height over
the rms of the map and the nearest atom; `--map` asks for `observed` (Fo), `calculated` (Fc), `double` (2Fo − Fc) or
`patterson` (Fo², or `patterson_calculated`, Fc²), whose peaks are the vectors between the atoms, with their length and the
pair nearest to them; F(000)² is left out. `--d-min` and `--step` (Å) set the reflections and the grid, `--phase` and
`--pattern` choose among several. `--d-max 4` leaves out reflections of a larger d and `--sigmas 3` those whose |F| is less
than 3 of its esds, which the data have to have; over MCP they are `d_max` and `sigmas` of the `map`, in the window fields
beside the kind of map. `--from own.txt` maps coefficients of your own in the cell of the phase, a line `h k l A B` for each
reflection with F = A + iB, or as `--columns "h k l Fo Fc phase - sigma"` names them (phase in degrees, `-` for a column that
is not used), and then `--map` says what is summed. `--f000 118` adds F(000) and `--scale 0.5` multiplies all of them.
The unique reflections are enough; a list that does not have the symmetry of the group, as after a shift of the origin, is
refused. `--from entropy.pgrid` reads a map itself, as one of maximum entropy: `.pgrid` and `.ggrid` of VESTA and Dysnomia,
`.grd`, or `.ccp4`, `.map`, `.mrc` of one whole cell. Its peaks get the nearest atoms, and planes and files are made of it as of any
other map; the cell must be that of the phase within 0.1 %, and the group is checked as above. Only `--scale` goes with it.
Over MCP both are `from` of the `map`, in the window "Map from a file…". The unit is e/Å³ with X-rays and fm/Å³ with neutrons. `--out map.ccp4` (or `.map`, `.mrc`)
writes one cell of the map as MRC2014, the format of CCP4, `--out map.grd` as text for VESTA, which does not read the other,
and `--out peaks.txt` the list. The phases and, where reflections
overlap, the shares come from the model, so a peak is a hint to test by a refinement. The intensities of a Le Bail fit get
the phases, and the scale, of the atoms that its phase has; without atoms there is only the Patterson map, in units of its
own, as for a phase from a list of strengths or amplitudes. A list of single-crystal intensities gives maps too: an
observation of several reflections is shared out among them as the model has it.
The last column of the list has the other peaks within 3.5 Å, at most six, as their number in the list and the distance.
`--moment` maps the magnetic moment in μB/Å³ in place of the nuclei, along `--along u,v,w` or the direction of the largest
moment. Neutrons see only the part of the moment across the scattering vector; the part along it is taken from the model.
Moments that repeat after several cells have a map of all of them, up to 12 along an axis, and x, y, z and the planes are
then of that larger cell; a wave that does not repeat has none. Flipping ratios give this map and not that of the nuclei:
each ratio is solved for the amplitude, and of its two solutions the one nearer to the model and to the equivalents is taken. Over MCP they are `moment` and `along` of the `map`, in the
window "of the moment along" under Density.
`--map observed --out lab6.mem` writes the observed structure factors, with their esds, for a density of maximum entropy
by Dysnomia, and `--out lab6.prf` the settings for it; `--map difference` those of the difference. All of the cell is
written, in P1. The data need σ. Both follow the manual of Dysnomia and are read back by it in the tests; neither was opened in it.
`--out lab6.fou` writes the coefficients of any of the maps, that of a moment too, and `--out lab6.inp` the input with which GFourier
and Fourier of the FullProf suite draw it, also in P1. These programs count h and −h as one term, so the input asks for half of F(000) and twice the sum.
`--plane 1,-1,0 --height 0.5` cuts the map along a lattice plane, there where hx + ky + lz = 0.5 (0 without `--height`), and
`--out plane.png` (or `.bmp`, `.svg`, `.eps`, `.ps`) draws one cell of it with contour lines, `--contour` rms apart, and the atoms within 0.5 Å;
`--out plane.txt` writes the values at its points. Over MCP it is `density` and `export` with `section`, in the window
"Density" of the Result and Export ▸ Density.

Mixtures print weight fractions. Their esds take the whole covariance of the fit, so those of two phases are equal.
`particle_um = 28.0` under every `[[phase]]` corrects them for microabsorption
(Brindley 1945). The sizes are never refined and change neither the fit nor any other value, so an assumed one goes
straight into the fractions. The correction holds for small contrast only; a warning says when it depends on the angle.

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

They share the structure and cell of every `[[phase]]`; instrument, zero, background, terms and scales belong to
each pattern, as `n/zero` and `n/PbSO4/scale`. An entry `"n/PbSO4/a"` in `[parameters]` gives the pattern its own
value, which can be free, fixed or tied to the shared one: `{ tie = "0.999 * {PbSO4/a}" }`. `patterns = ["n"]` under a
`[[phase]]` leaves it out of the others, as for a phase that only one temperature or one sample has. The esds of unequally
weighted patterns stay those of the data. `hrpd lebail` leaves out the lists of intensities and G(r), which have no
lines to take intensities from: a note says so, and what only they have keeps its value. Neutron scattering lengths come from
[periodictable](THIRD-PARTY-NOTICES.md); `lengths = { Li1 = -2.22 }` under `[[phase]]` sets them by atom (fm), and
`Gd1 = [6.5, -13.82]` gives an absorber its imaginary part too, with either sign, for one wavelength. Nuclei with
a resonance near thermal energies (Sm, Eu, Gd, Cd and some isotopes) are refused without one, except in a Le Bail
fit; elements whose published lengths disagree are named in a note with the value and its source. For neutrons
only the absorption by μR or μ that the input gives is corrected.

A bank of a neutron time-of-flight instrument has times (µs) in place of angles and a calibration in place of a
wavelength; several banks are several `[[pattern]]`:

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

A file of several banks, or one that does not say how it is laid out, is given its layout in the words of `--as` of the changes of patterns below; the banks
of time, intensity and σ of ISIS are format 14 of FullProf, whose intensities are taken times 1000 unless a line `# fac_y` says otherwise:

```toml
[data]
file = "banks.gss"
as = "fullprof:14,2"               # the second bank; or "gsas-times:2", "columns:1,3"
```

In a project it is `as` of `load_data` and "read as" beside "Load data…". The same goes for energies and for G(r).

`absorption` is also `{ exponential = { coefficient } }` for exp(−Aλ²), `{ exponential_linear = { coefficient } }` for
exp(−Aλ), A being `pattern/absorption`, `{ plate_backwards = { mu_t, per_angstrom } }` for (1 − exp(−2μt))/2μt at any angle
of the bank, and `{ annulus = { mu_r, per_angstrom, inner } }` for a hollow cylinder whose inner
radius is `inner` times the outer one R of μR. `pattern/inner` can be refined where the drawing of the holder is not to be
trusted; the absorption and the displacement parameters imitate it, so fix those first. `cylinder` takes a
fixed `smallest = 0.01`, the transmission wherever it would be less. `annulus` takes the walls of its
holder as `wall = { thickness, mu_r, per_angstrom }`, all three by the same R: one wall around the specimen and one within
the hollow, or only the outer one with an `inner` of 0, a solid specimen in a can. They are fixed, and only their absorption is
calculated: what the holder scatters belongs into a phase or an excluded region.

The time is zero + difC d + difA d² + difB/d, the Gaussian variance sigma0 + sigma1 d² + sigma2 d⁴ +
sigma_over_d2/d² + sigma_times_d d and the Lorentzian FWHM gamma0 + gamma1 d + gamma2 d², all under `pattern/`. The sigmaQ of files
before version 31 is sigma_over_d2. The pulse rises with alpha0 + alpha1/d + alphaQ/√d and falls with beta0 + beta1/d⁴ +
betaQ/d² (back to back), or has the alpha0, alpha1, beta0 and kappa of Ikeda and Carpenter; `crossover` has a second
set for epithermal neutrons, whose names end in `_e`; `symmetric` has neither rise nor fall (Npr = 7), for long pulses. Start with sigma1 and the rates near those of the instrument: a
peak below a third of a bin is refused. An `.instprm` file of GSAS-II for times of flight is not read.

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

The channel is zero + gain E + gain2 E² with E = hc/(2 d sin θ), the Gaussian variance sigma0 + sigma1 E + sigma2 E² and
the Lorentzian FWHM gamma0 + gamma1 E, all under `pattern/`. The gain and the cell determine only their ratio, so one of
them stays fixed. The coefficients are keV and 1/mm, an edge as the same energy twice; `size_mm` is the radius of a
cylinder (`pattern/radius`) or the thickness of a plate (`pattern/thickness`). With `anomalous = "table"` every
reflection has the f′ and f″ of its own energy; within 0.2 % of an edge they cannot be trusted.

`curve` is exp(Σ cᵢ Tᵢ), Chebyshev polynomials over a range that holds the data, 1 to 8 of them; the cᵢ are
`pattern/spectrum/1` and so on. A smooth spectrum and the displacement parameters look alike, exactly so from two terms
on, and it can take up the intensities that a wrong position leaves. So refine it on a phase of known structure with the
positions and displacements fixed, then fix it; refined with those of the only phase, it gives a warning. That of a bank of
times of flight is the same with its range in µs; FullProf has only a fixed spectrum there.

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

`diameters = { NaCl = { mean = 50, degree = 4 } }` is for spheres of many sizes: the diameters d are distributed over the
atoms as dⁿ exp(-d (n + 1)/mean), n the degree from 3 to 100, with the variance mean²/(n + 1).
`thicknesses = { clay = 20 }` is for phases that are sheets of this thickness in Å, many times as long and wide,
`<phase>/thickness`. FullProf's description of G(r) has their formula, its MolPDF no keyword for them.

Narrow peaks can go with the molecule in place of the distance: `molecules = { urea = "all" }` takes all atoms where the
phase lists them as one molecule, and `{ urea = [["C1", "O1", "N1 -x,-y,z"]] }` names the atoms of each; two atoms will do for a
single bond. The space group makes the other molecules. Pairs within a molecule and those nearer than `within` share
the ratio. With `exponential = true` they have 1 - exp(-s r) times the usual width instead, s being `<phase>/sharpening` in 1/Å.

`hrpd pairs nacl.json --reach 5 --out pairs.txt` tells which pairs a peak is made of: their distance, the two atoms, how many
the cell has, the area of the peak in the radial distribution function and its width, with the factor on it for near pairs.
In the window it is Reflections under Tools, with the distance as a field, over MCP `pairs` or `export`.

The radiation gives the weights of the pairs; there is neither a wavelength, a polarization nor a background. The peaks are
as wide as the displacement parameters of the two atoms, narrowed by `<phase>/delta1` and `/delta2` for near pairs that move
together; `pattern/qdamp` and `pattern/qbroad` are the resolution of the instrument. As is usual, a peak is a Gaussian at the
mean distance, as wide as the motion along the pair. Motion across it, which moves and skews the true peak, counts only
as if it were the same as along it, so strongly anisotropic atoms bias the cell: by up to 0.00004 Å for a perovskite, by
0.0006 Å in c of 4.6 Å for layers whose U33 is four times U11 (exact G(r), 1.5 to 20 Å). The points of a G(r) are not
independent, so its esds are too small when it is finer than π/Qmax. Neutron weights are the scattering lengths and X-ray
weights the form factors at Q = 0 without f′. Refused with it are corrections, magnetic and modulated structures, spread
atoms, faults, electrons, bins, Le Bail and density maps; its scales give no weight fractions.

`hrpd sequence` refines the stages of the input first, then each file from the last accepted result, or from the
input with `--start initial`. A file is accepted if its fit converged on a solution; one that is not, or cannot be
read, is recorded and the next one starts from the one before. Every frame of an NXazint1d file counts as a file;
`--frames 3`, `--frames "2 to 9"` or `--frames "1 to 500 by 10"` picks some. Of a joint refinement several patterns can
change together, each with its own instrument and corrections: with `--pattern edge --pattern far` the first half of the files
belongs to `edge` and the second, in the same order, to `far`; a pattern that is not named keeps its data. Series has a
button for the files of each further pattern, and `run_sequence` takes them in `others`. The files are cut to the range of the input's
data. The table is CSV and is written file by file. What an NXazint1d file says of each frame, such as `sample/temperature (K)`,
is a column of it, and Series in the window can plot against it. The values of a further pattern have its name before them, as in
`far/sample/temperature (K)`.

At the end comes a summary of every refined quantity over the accepted files, with the shares of the phases and the volumes
of the refined cells: lowest, highest, the mean weighted by the esds, and the slope of the straight line against the file
number, the values given for the files, or `--against "sample/temperature (K)"`. Chi2 near 1 means that the values scatter as
their esds say, as a constant or as a line. Without esds, as for Rwp, every file counts the same and the esd comes from the
scatter. Series shows it above the plot, `job_status` has it in `summary` (`against`), and it is the group `summary` of the HDF5
file. "Save table…" and `export` with the kind `series` write the table of a sequence that was run without one.

A click on a file in Series shows its curves and its result, with its own refined values; the present model stays as it is.
`plot` and `get_result` do the same with `job` and `file`. The data file is read again, and refused if it has changed.
What the files do not say, such as the temperature of a `.xye` file, is pasted under "X axis" with its name and unit, one value
for each file in their order (`x_axis` in `run_sequence`). It is a column of the table, and the parameters can be plotted
against it. The command line takes it as `--x-name temperature --x-unit K --x-values "300 290 280"`.

A text file can name the data files with their temperatures, one in each line: `run_1.xye T=5K`, or `run_1.xye 5`, as a
number alone is a temperature in K; `run_1.xye P=2GPa` names another quantity. The files are looked for beside the list, a name
with blanks stands in quotes, and what follows `#` or `!` is a remark. For several patterns together a line names a file of each.
`hrpd sequence lab6.h5 --list run.txt` takes such a list, as "List…" in Series and `list` in `run_sequence` do.

"Side by side" in the lower part "Series" shows the files of a series together, before or after they are refined: as lines one behind the
other, as a surface, or from above with the intensity as colour. A drag turns the first two; in the third the pattern under the
pointer is named below, a dragged range is enlarged, and a double click shows all again. The patterns stand in their order or
by a value they have, such as the temperature. Those with other points are brought to the points of the first one for the
picture alone. An AI client has `plot_series`, which also writes these formats to a file.

"Combine" below it writes the sum, the mean or the difference (the first less the second) of these patterns as a new data file,
each multiplied by a factor first if you give them. `hrpd combine difference sample.xye can.xye --factors 1,0.8 --out less.xye`
and the tool `combine_patterns` do the same. Instead of factors you can give the counts of the beam monitor, "by monitor" or
`--monitors 1000,1200`: all patterns are then scaled to the mean of these counts, or to the one of `--monitor-to 1000`. The monitor
counts are taken as exact. Uncertainties are carried along; a file without them is taken as counts. A new file
named `.h5` is an NXazint1d file: it keeps the wavelength, the corrections and values such as the temperature that the NXazint1d
files have (of a sum or mean the mean value, of a difference that of the first), and leaves out what they do not agree on, with a
note. Any other name gives text (`.xye`), which holds the points alone. Combine only
what was measured alike: a measured background is better refined with a factor of its own than taken off.

In the window, Tools, Pattern operations makes other data of one pattern, the one shown or a file, and draws them before they are
written; the AI client has `change_pattern`. The slope at each point is that of a parabola fitted to the points around it, three or
more, and is not taken over a gap: `hrpd pattern derivative sample.xye --points 7 --out slope.xye`.
The same points over 2θ at another wavelength, times of flight, energies, d, Q, 1/d or sin θ/λ:
`hrpd pattern convert sample.xye --from angle:1.5406 --to Q --out q.xye`; a project knows its own axis, with its zero shift.
The efficiency of a detector comes from a sample that scatters evenly, each point by the smoothed curve:
`hrpd pattern efficiency flat.xye --smooth polynomial:101 --out efficiency.xye`. Any text file of places and efficiencies then
corrects a pattern: `hrpd pattern correct sample.xye --efficiency efficiency.xye --out corrected.xye`.
`adjust` does what is asked for in this order: places times `--stretch` and plus `--shift` (one number, or z1,z2,z3 of
z1 + z2 cos θ + z3 sin θ), the range `--from` `--to`, `--smooth`, the background off (`--background 15`, found in so many parts, or
the points of `--background-file`), values times `--factor` and plus `--offset`, and equal steps, each new point the mean over its step:
`hrpd pattern adjust sample.xye --shift 0.02 --background 15 --step 0.02 --out even.xye`. It also says what share of the area is above
the background, which is that of the crystals if all below it is of what is amorphous. This is for other programs, for a look or for a table: a refinement is better given
the data as measured, with a zero shift and a background of its own.
A file that does not say how it is laid out is read with `--as` by all of these: `--as fullprof:3` with FullProf's number of the format
(`Ins`), `fullprof:14,2` for its second bank, `gsas-times:2` for a bank of GSAS by time of flight, or `columns:1,3` for the third of many columns,
with a third number for the uncertainties: `hrpd pattern adjust many.dat --as columns:1,3 --factor 2 --out third.xye`.
The area between two places is given with and without a straight background, through the means of a few points at each limit, and with
the height, the centroid and the width of what stands above it: `hrpd pattern integrate sample.xye --from 20 --to 24 --ends 5`, or
`integrate_pattern`.

Accepted does not mean that the model still fits: a refinement also converges on a phase that has changed. An accepted file
gets a warning if its Rwp is more than 1.5 times (`--rwp-factor`) the lowest one so far in the series, and if a parameter is at its bound.
The table has both, `starts here` marks where the Rwp begins to be too high, and the last line of the output counts the
files with a warning. The exit code does not change.

`hrpd peaks` lists the peaks of a pattern with their place, d, width, height and area, each with its uncertainty. A peak is
listed if it stands out by `--significance` of its standard deviations, 5 unless told otherwise; data without uncertainties
get them from their scatter. A top
broader than the others is listed as two lines where these fit it better than one. A bump whose like stands beside
other strong lines too belongs to the shape of the lines: it is listed, but not used. A peak
only about one data point wide is not told from scatter. The list belongs to the project: `--save` keeps it, `--add`,
`--remove` and `--unused` change it, `--within 3=0.02` says how far a cell may place the reflection of peak 3 from it (without this it
comes from the fit: 3 esd, at least a third of the width or 0.03°), and over MCP `find_peaks`, `edit_peaks` and `list_peaks` do the same as the window's
Tools, Peaks of the pattern. `--smooth polynomial:7` (a parabola fitted around each point) or `--smooth fourier:6` (no period
shorter than 6 points is left) looks for the peaks in smoothed counts. The window draws the smoothed curve while Peaks of the
pattern is open, and `find_peaks` and `plot` take `smoothing`. It is for looking and searching only: peaks and model are always
fitted to the measured counts, and the search allows for neighbours that smoothing has made alike. "Other lines" in the same tool
shows where the planes under the pointer, or of the chosen peak, reflect Kα2, Kβ and Lα of tungsten as well, for tubes of Cr, Fe, Co,
Ni, Cu, Ga, Mo, Rh and Ag, and any wavelength typed there; `other_lines` gives the same places over MCP. A weak peak there is not of the
sample. A new search replaces the list, and none of this changes the model or its refinement. `--threads` (`threads` over MCP)
limits the processors that find and fit the peaks, also where `index` and `propagation` look for them first; the peaks do not depend on it.

To let another program look for the cell, `hrpd peaks data.toml --table found.dic` writes the peaks that are used as an input file of DICVOL. The
ending says for which program: `.dic` DICVOL, `.tre` TREOR, `.ito` ITO, `.mcm` McMaille (which wants the file renamed to `.dat`) and
`.cdt` CRYSFIRE. The shifts of the pattern are taken off, and the settings are the usual ones of the program, to be changed in the file. Times of
flight and energies go as d, for CRYSFIRE as the angles they have at 1.5406 Å. ITO wants 20 lines at least and McMaille 12. The
window's Export… in the same tool and `export` with the kind `peaks` over MCP write the same files. The first three were tried in
their programs, McMaille and CRYSFIRE only against the published description and examples.

An unknown sample needs no `[[phase]]` for either command; this is a complete `data.toml`:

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

With a crystal monochromator at 2θ_M, before or behind the specimen, a tube's light has p = m/(1 + cos²2θ_M) +
(1 − m)/(1 + |cos 2θ_M|), with m the share that reflects as a mosaic crystal (1 if not given, 0 for a perfect one). The
window has the same under New… and as "monochromator 2θ" of a pattern, and `set_model` takes it as the
polarization of `x_ray`.

In the window, Tools, Instrument widths fits all peaks in use of the list together with one law of their widths: U, V, W, X, Y
and, if the pattern has it, the axial divergence. The place and the area of each peak are free, so neither a cell nor a structure is
needed; the pattern should be that of a standard whose grains are large and free of strain. A constant can be held at a value. The picture
has the width of each peak by itself beside the law; a peak far above it is of something else or is two, and is better taken out of the
list. Of times of flight the constants are those of the pattern: σ² and γ by powers of d and what its pulse has, the rates α and β
for `back_to_back`, the times 1/α and 1/β and κ for `ikeda_carpenter`, the times of both kinds of neutrons for `crossover`, nothing
more for `symmetric`. The place of a peak is the time of its pulse and not the top of the curve. `crossover` and `crossover_width`
stay at the pattern's values unless they are asked for, since the calibration has them too. Two constants of `back_to_back` are laws of
other programs that the pattern has no parameter for, `alpha_over_d2` (α by 1/d²) and `beta_over_d` (β by 1/d); with one of them the
file and the pattern get a list by d-spacing (Res = 5) in place of the law. After the law, "of its own for every peak" fits σ², γ, α,
β or κ of each peak by itself (`each` over MCP, `--each` on the command line), and the file and the pattern get such a list too. For
other pulses than `back_to_back` FullProf's files have lists of σ² and γ only: single values of the pulse are then told but neither
written nor given to the pattern. With an "error of the places" above 0, in steps from one point to the next, the distance of every point to the curve is made
least along both axes (orthogonal distance regression), for sharp peaks on few points or an axis that is not exact; `place_error`
over MCP. The result goes to the pattern, to a resolution file of FullProf (`.irf`, read with Res = 1, over times 5, or 6 for `crossover`) or to the values of an
instrument (`.json`) for new projects. An AI client has `fit_resolution`. On the command line
`hrpd peaks data.toml --widths widths.irf --refine U,V,W --hold X=0,Y=0` does the same with the peaks that it finds or, with `--keep`,
those of a saved project; `--to-pattern` with `--save` gives the widths to the pattern.

`hrpd peaks data.toml --williamson-hall sample.whp` gives the size of the crystallites and the strain in them from the
breadths of the peaks in use, and Tools, Size and strain draws it. β* is the area of a peak over its height, in 1/d. One line is
that of Williamson and Hall, β* = 1/D + 2ε/d, which adds the two breadths; the other, the average of size and strain,
(β* d)² = β* d²/D + (2ε)², is for a Lorentzian of the size and a Gaussian of the strain. D is averaged over the volume, in Å, and
ε is Δd/d. `--without-instrument` takes off the widths that the pattern has, with its resolution file, its Gaussian and its
Lorentzian part each by itself, so they have to come from a standard; it is for scans of angles only. Without it the size comes
out too small. The points go to a file of WinPLOTR with their h k l, 0 0 0 if no phase has a reflection there: 1/d and 1000 β* in
`.whp`, β* d² and (β* d)² in `.ass`. An AI client has `williamson_hall`.

`hrpd resolution lab6.h5 --out lab6.irf` writes the widths that a refined pattern has as such a file, to be read for other
samples. The sizes, strains and own widths of the phases belong to the sample and are left out. For times of flight it is a
file for Res = 5 with the calibration and a list of σ² and γ at 100 d-spacings over the range of the data, with α and β in the list
for `back_to_back` and as constants for `ikeda_carpenter`; `difB` has no place in it. With the pulse `crossover` it is for Res = 6,
where `difA` has none. In the window it is "Widths of …" under Export, over MCP `export` with
`widths`.

`hrpd index` looks for the cell from the first 20 of these peaks (`--lines`), in all crystal systems or in those of `--systems`.
Up to five of them may belong to another phase (`--impurities`, up to all but five), and the places may have a zero shift. Two methods look for
themselves, trial of small indices and dichotomy of the cell edges; the second then only confirms a good cell of the first.
A third one, `--methods zones`, looks for planes of the reciprocal lattice among the lines and puts them together to orthorhombic,
monoclinic and triclinic cells. High indices do not trouble it, as they come where one axis is short; when no cell is sure and the first six peaks
lie in one zone, a note says so. Where one zone holds nearly all of the 20 lines, this method takes further ones, up to 60, until some
lie beside it: only those give the third axis. A zone that is known is given by the d of two reflections and the angle between their vectors
(`--zone "4.157 2.94 90"`) or by the places of two peaks (`--span "11.41 16.16"`), and none is looked for then.
The largest volume (`--volume`) comes from the stretch where the lines are densest, with at least 40 % of the places seen there in
the triclinic and monoclinic systems, 33 % in the orthorhombic and 20 % in the others; give it where more are missing.
What is known of the cell shortens the search: the longest edges and the angle (`--longest 12 --beta 90,125`), the smallest volume
(`--least-volume`), and the weight of a formula unit with the density (`--weight 203.8 --density 4.71`), of which the cell then holds a whole
number within a tenth of the density (`--density-error`). The edges and β are those of the setting that is told.
`--try "4.16 4.16 4.16 90 90 90"` looks for nothing: this cell, and others given the same way, is refined on the peaks and judged, with the
indices of every line. `--try-file found.sum` takes the cells of a summary of CRYSFIRE instead, which other programs filled; the same
cell found by several stands there once. This was tried on the lines that the CCP14 tutorials show, not on a file of the program itself.
Over MCP it is `cells_file` of `index`, in the window "From .sum…" under What is known of the cell.
A peak that is wider than its neighbours counts as several merged ones, and its place as less sure.
The cells are ranked by the ln of the odds against so good an agreement by chance, for as many cells and choices of left-over lines
as were possible, and told with de Wolff's M(N), F of Smith and Snyder and the indices of every line. With many lines left over cells of
chance have an M of 50 as well, but a rank below 0 mostly; a `NOTE` says when the rank is below 10, or when the next
cell is about as good. A cell is called centred only if enough of its lines are seen to tell. Each cell is tried against the smaller ones that explain the same lines. Without a clear answer in the
high symmetries the low ones take long: the search ends after 5 minutes (`--minutes`) with what it has, and says so.

`hrpd index lines.txt --as d` takes a plain list instead, of a table or another program: a text file with a place on each line, d in Å,
`q` = 2π/d in Å⁻¹, or `2theta` in degrees with `--wavelength 1.5406`. A second number on a line is the error of the place, not an
intensity; `--error 0.01` gives one for all, and without either it is 0.02° of 2θ or 0.0015 Å⁻¹ of q. Only angles have a zero shift.
There is no pattern then to compare the cells with, nor for `--lebail`. Over MCP it is `places` of `index`, in the window "A list of places instead".

For a mixture give more lines and leave more of them over, say `--lines 40 --impurities 30`, and the number of phases with `--phases`:
the peaks that the first cell explains are taken out of use, and the next cell is looked for in the others.

Then the first three cells (`--compare`, 0 for none) are fitted to the whole pattern without a structure, each with all space
groups of its lattice, and a cell called P with the centred groups too. Groups that forbid the same reflections stand in one row, since only the structure tells them apart.
`behind` is the ln of the odds of the best row against this one; below 5 the pattern does not decide, and a `NOTE` says so.
A wrong cell falls behind because it leaves peaks unexplained or needs reflections where there is nothing.
`--lebail fit.json` writes a project with a phase of that cell without atoms and its Le Bail fit; `--cell` and `--group`
choose others than the best for the first phase, `--name` names the phase.
Over MCP these are `index`, `compare_cells` and `add_cell`, followed by `le_bail`; `job_status` with `cell` gives the indices of
another cell. In the window: Tools, Cell from the peaks.

`hrpd propagation` looks for the propagation vector k of the first 24 peaks (`--lines`) that no phase of the pattern explains; with
`--all-peaks` also of those at a reflection, for the difference of a cold and a warm pattern. It needs the cell and the group of the phase.
The special points of the Brillouin zone come first, then its lines, planes and any other vector (`--up-to`), and what is free in k
is refined on the places, with its esd. `--commensurate` keeps to fractions up to eighths, `--orders 2` counts satellites at 2k too,
and a fifth of the peaks may belong to something else (`--impurities`). Where one vector leaves peaks over, two are tried.
With `--points 90` sets of special points, the zone centre included, come first: if one, two or three of them together explain at least
90 % of the peaks, the smallest such sets are the answer, and lines, planes and general vectors are not tried.
The rank is the ln of one over the number of vectors that would do as well by chance, so a special vector needs fewer peaks than a
general one: with six peaks a vector without a special place cannot be told from chance, and a `NOTE` says so below a rank of 3.
Special places are given with their letter and as an expression, such as `line Λ (0, 0, u)`. The letters are those of Cracknell, Davies,
Miller and Love for the standard axes of the lattice, from the tables of Y. Hinuma et al., Comput. Mater. Sci. 128, 140 (2017); planes
and general vectors have none there.
With `--supercell 4`, or `--supercell 2,2,6` for each edge, it looks for a multiple of the cell instead: each is judged by R, the sum
over the peaks of the distance in 1/d to the nearest reflection as a part of 1/d, and by the figure of merit 100/(R · reflections). Only how
far the first is ahead of the second says something. If no multiple explains the peaks, the vector is no simple fraction.
A cell that is a little off hides the right multiple. `--cell-within 0.02` lets the edges move by so many Å, `--cell-within 0.02,0.1` the
angles too, by degrees, and six numbers each constant on its own; what the symmetry ties stays tied. Cells spread over this room are
tried, and for each multiple the best of them are refined on the peaks, so there must be clearly more peaks than free constants.
Over MCP this is `propagation_vector`, followed by `set_magnetic`. In the window: Tools, Propagation vector; from there the vector goes to
the phase, as satellites of a Le Bail fit or on to the moments of its atoms; two vectors that belong together go on together.

`hrpd zone cold.toml` gives the first Brillouin zone of a phase: its faces, and the special points and lines with their letters in one part of
it that the symmetry repeats. The propagation vectors of the phase, and each `--vector "0.5 0 0.5"`, are moved into this part and named. In the
window Tools, Brillouin zone draws it in 3D, points as balls, lines in blue, vectors in orange; a button beside a vector that was found leads there too.
Over MCP it is `brillouin_zone`, and `export` of `picture` with `zone` writes the picture.

`hrpd cell "a b c α β γ"` takes any cell of a lattice, with its centring (`--lattice`), and lists the reduced cell of Niggli and the
usual cell of each symmetry that the lattice has, the highest first, then for each two-fold axis one that is P or C, and
after a C one the I-centred one of the same axis; rhombohedral cells are on hexagonal axes. `off` is the largest angle by which an axis misses its direction, and `--within` (1°)
how much is let pass: 0 is exact, more may be chance or a small distortion, which the splitting of peaks decides. The new axes stand
in the old ones by rows. The lattice may have more symmetry than the crystal. An AI client has `conventional_cell`, for a phase of the
project as well, and so has the window: Tools, Conventional cell. From there a Le Bail fit adds a phase in the new cell, without
atoms, and Move the phase takes one of the project to the new axes as it is.

`hrpd axes project.json phase "1 0 1; 0 1 0; -1 0 0" --save new.json` is that move: new axes in the old ones by rows, any vectors of
the lattice that are right-handed, and `--origin "0 0 0.25"` in the old axes. Atoms, displacements, moments with their waves, symmetry,
special positions, ties, limits, restraints, texture, rigid bodies, and strain, size and shifts by direction go along in every pattern,
and the calculated pattern is compared: if it moves by more than a millionth of its highest point, nothing is changed. A phase by Le
Bail has no such check. No symmetry is added. Limits that have no meaning on the new axes are dropped with a note. Layers with faults
and layers without order go along while the axis of their stacking stays. Modulated phases and a strain whose law of h, k, l is another
one there are refused by name. Over MCP this is `change_axes`. The word `standard` in place of the axes takes the phase to the standard
setting of its space group in the tables, with the origin there: `hrpd axes new.json phase standard --save usual.json`, in the window the
button in Tools, Conventional cell. A monoclinic cell gets the shortest axes that leave the symbol as it is.

`hrpd lower project.json phase "-x,-y,-z; -x+1/2,-y,z+1/2" --save new.json` writes a phase in the subgroup that these operations make, for
a structure that turned out to have less symmetry. The crystal and its calculated pattern stay the same: `Fe` becomes `Fe_1`, `Fe_2` and
so on where the subgroup no longer relates the atoms, each with its displacements and its moment. What came of a refined number is
refined, what came of a tied one is tied, and what the symmetry held before is fixed and named in a note. A small step away from there
helps the fit, as at the place of the higher symmetry the pattern may not say which way an atom goes. Occupancies and isotropic
displacements of the parts are tied to the first one. A restraint of a distance holds the one that it names, no longer all that were
equal to it. In a phase with moments the operations are those of its magnetic group; without any, the phase takes the symmetry of its
moments as a whole. A subgroup keeps the cell: for one that loses translations go to the larger cell with `hrpd axes` first. Refused by
name are modulated phases, layers with faults, rigid bodies, moments with another wave vector than 0, and anything whose pattern would
change, such as a texture or a strain by direction with terms that the subgroup writes otherwise. An atom whose rounded coordinates,
as 0.33333 for 1/3, lie beside its special position is put exactly there first, which a note tells with both coordinates; so does
`hrpd stack-layers`. Over MCP this is `lower_symmetry`, and
in the window the button Write in it below the subgroups of the phase.

`hrpd random-displacements model.toml phase --box 0.2 --supercell 4,4,4 --seed 1 --save disorder.json` makes a model of disorder: the
phase becomes a supercell without symmetry, and each atom goes anywhere in a cube with an edge of 0.2 Å round its place. `hrpd simulate`
then writes the pattern, with the weaker reflections and with the diffuse scattering between them, on a grid that is finer the larger
the supercell is. The mean square displacement along any direction is a twelfth of the square of the edge, on top of the displacement
parameters. Phases that `hrpd lower` refuses are refused, and more than 20000 atoms. Over MCP this is `random_displacements`, and in
the window the button Displace at random of Tools, Conventional cell.

In the window, Tools, Trial cell moves a cell by hand: a phase's own or one with a space group that you type. There is a slider for each
constant that the space group leaves free, and the last row under the curves shows where the reflections go. With a list of peaks it
counts those that have a reflection within half their width and names the others. The project stays as it is until the phase takes the
cell, or a typed cell becomes a phase for a Le Bail fit. An AI client has `trial_cell`. Satellites and magnetic reflections of the
trial cell are not shown.

`hrpd groups` lists the space groups, or with `--magnetic` the 1651 magnetic ones, by a part of the symbol (`"n'ma'"`), a number,
the crystal system, the lattice or the type. `hrpd magnetic-group "Pn'ma'" --point "0.5 0 0"` prints the operations of one, the net
moment that it allows, and the site and moment at a point; `--axes` and `--origin` bring it from the setting of the BNS tables to
that of a phase. P21' may be P2 with 1' or P2_1', and is refused for the number instead. An AI client has `find_groups` and
`magnetic_group`, and the window Tools, Space groups. There the operations of a magnetic group go to a phase whose moments are given
by atom; a translation with time reversal that the nuclear cell does not have is given by a wave vector instead.

Operations are named by the same command, tool and window: `hrpd magnetic-group "-x+1/2,-y,z+1/2,-1; -x,y+1/2,-z,1; -x,-y,-z,-1"`
finds the group that they make, its BNS and OG numbers, its magnetic point group, and the axes and the origin of the tables in
their own. A magnetic Hall symbol after González-Platas, Katcho and Rodríguez-Carvajal (J. Appl. Cryst. 54, 338, 2021) does as
well, with a change of axes and origin after a colon: `hrpd magnetic-group "-P 4n' 1'u : -a/4-b/4,a/4-b/4,c;-1/8,-1/8,0"`. One that
could also be a BNS symbol needs the word before it, as `Hall P 4 2`.

`hrpd absences fit.hrpd --to 40` tells which space groups go with the intensities of a Le Bail or Pawley fit: those that forbid no
reflection that is seen, the ones with the fewest reflections first, then those with a single place against them, which is named.
Fit with a group without glide planes and screw axes first. Reflections nearer than `--apart` widths count as one, and what is seen
is above `--seen` percent of the strongest and above `--sigmas`, 3 if left out. It takes an .hkl file of FullProf from profile matching too, with
`--system`. An AI client has `groups_from_reflections`, and the window Tools, Space groups, From reflections.

`hrpd magnetic-group "P_c4/mcc" --in project.hrpd --phase name --wave 0,0,0.5` finds where the group can lie in the axes of a phase:
for each place that is not a domain of another one the axes and the origin, the operations for the phase, and the moment that each
atom may have. The wave vector is that of the phase if left out, and has to be 0 or half a vector of the reciprocal lattice. An AI
client has `place_magnetic_group`, and the window the button Places in, with Use place for a phase whose moments are given by atom: its moments
keep their sizes and turn to where the group lets them be.

`hrpd magnetic-subgroups --in project.hrpd --phase name --no-grey` lists the magnetic groups that moments with wave vector 0 can have in
a phase: the subgroups of its space group with time reversal, one of each class of conjugates, with index, type, BNS number, the axes
and origin of the tables, and operations that make it. `hrpd magnetic-subgroups "Pnma1'" --all` does so from a group by name, by its
operations or by a Hall symbol. They keep the cell, so a wave vector of 1/2 needs the cell after which the moments repeat:
`--axes "2 0 0; 0 1 0; 0 0 1"`. The index is 2 unless `--index` or `--all` say otherwise, and `--kind 4` leaves one type. `--pick 3
--point "0.5 0 0"` takes one from the list, prints an operation for each of its domains with its kind (time reversal, antiphase,
inversion, orientation) and the sites into which that one falls, each with its moment. Operations of superspace,
`"-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1"`, are taken too; a subgroup is named by the group of
its average crystal. An AI client has `magnetic_subgroups`, and the window Tools, Space groups, Subgroups, where one
becomes the magnetic symmetry of a phase.

`hrpd modulated-site "-x1,x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1" --point "0 0.2 0"` prints what a superspace group lets the waves of an atom
be: the operations that keep its average position, for each harmonic the cosines and sines of position, occupancy, displacement
parameters and moment in the names of the parameters of a phase, how many parts are free, and the waves of each equivalent atom.
`hrpd modulated-site --in project.hrpd --phase name` does so for the atoms of a modulated phase, whose own waves then go round the
orbit in numbers. `--harmonics "1; 2"` takes other orders, and `--amplitudes "D 1 0.01 0 0 0 0 0"` brings given ones to what the site
allows: D for the position, O occupancy, B Uiso, U tensor and M moment, then the number of the harmonic, the cosines and the sines.
All waves count from x₄ = k·r of the atom's own average position. Where an operation mixes axes of different lengths, those of the
tensor hold for a phase, whose cell is known, and not for operations alone. The Legendre terms of a crenel are not told. An AI
client has `modulated_site`, and the window Tools, Space groups, Magnetic groups, where Waves in is for a phase and operations of
superspace bring the fields for a site.

`hrpd superspace-groups "P n m a"` lists the superspace groups that a group of the average crystal makes with a wave: with every kind
of wave vector that it allows, one group of each class that a choice of axes, origin or wave vector joins, and operations that make it,
as `modulated-site` and a modulated phase take them. `hrpd superspace-groups 62.442 --pick 4` does so for a magnetic group and prints
the operations of the fourth, with its centring translations; `--grey` adds time reversal by itself to a space group. `--waves "0 0 0.31"` leaves the groups with these
wave vectors, and `--count 2` takes two of every kind, or three. `hrpd superspace-groups --in project.hrpd --phase name` is for the
space group of a phase in its own axes, with its wave if it is modulated. After the wave vector a symbol has a letter for each place of
the average one: by which part of a turn the phase goes, 0, s 1/2, t 1/3, q 1/4 or h 1/6, and one more for time reversal. There are
letters for one wave and groups in the axes of the tables. The origin along the wave decides between equal symbols, so a published
list may write the same group with other letters. The groups are worked out and not read from a table: their numbers are those of the
list, not published ones. In eight magnetic groups (BNS 3.4, 4.10, 6.21, 7.28, 10.47, 11.55, 13.72 and 14.82) the published
table has one entry more with one wave, which the axes a − 2c turn into another of its entries. A phase takes one wave, and operations that are signed permutations of its axes. An AI client has
`superspace_groups`, and the window Tools, Space groups, where Use for gives one to a modulated phase.

A group of types I to III has the same symbol after Opechowski and Guccione as in the BNS tables; for type IV the number stands
alone.

`hrpd search` looks for the positions of the atoms of one phase by simulated annealing. It knows the cell, the space
group and what the CIF says about element, occupancy and displacement of every site; coordinates in the CIF do not
count, except that an atom on a special position stays on it, and with `around`. That searches near a start that is known in
part: atoms and centres of bodies, their angles and torsions as far as it says, and a length or a bond angle within a body, if it is
free in the project, by a quarter of the distance or 10°. The stages of the input come first, as Le Bail fits, and
the intensities of the last one are what the structure has to explain. Rigid bodies move as a whole, and a distance or
angle inside one is searched only if it has limits. A position tied in `[parameters]`, `set_parameters` or the table of
parameters to others, as `"A/Si2/x" = { tie = "2 * {A/Si1/x} - {A/O1/z}" }`, is no variable of its own: it follows them.
So the amplitudes of displacement modes, to which the positions are tied, are searched between their limits.

If the crystals are oriented, refine r of `march` or the harmonics with a phase of known structure in the same specimen, or take
it from another measurement, and leave it at this value: the intensities are divided by it, with `profile` too. A Le Bail fit
cannot tell it from the structure and holds it fixed.

```toml
[search]
fixed = ["A/Pb/y"]                            # stay where they are
limits = { "A/so4/theta" = [0, 90], "A/so4/chi" = [0, 120] }
# around = { distance = 0.4, angle = 30 }     # Å and degrees on either side of the present values, where there are no limits
periodic = ["A/so4/chi"]                      # its two limits are one place; at other limits a move turns back
options = { runs = 10, seed = 1, cycles = 400 }   # also threads, cooling, temperatures, first_temperature, contact_weight, weights, same_within and what is told below
overlap = { within = 0.7, error = 0.03 }      # widths below which reflections count as one; relative error added
# overlap = { equal = true }                  # every intensity counts alike, whatever its σ
# overlap = { first = 50 }                    # only that many intensities count, from the start of the list
# cost = "absolute"                           # Σ|obs − calc| / Σ obs whatever the σ, the usual R; otherwise squares over σ
# scale = "kept"                              # compares at the scale of the project instead of the best one of each trial
intensities = "list.int"                      # in place of those of the pattern
# points = "list.spr"                         # the points of a profile as sums over the reflections of that list
# profile = true                              # compares every point of the pattern; without the two lines above
[[search.contacts]]
nearest = { atom = "S", to = ["O1", "O2"], number = 4, distance = 1.47, sigma = 0.05 }
[[search.contacts]]
apart = { atoms = ["Pb", "Pb"], least = 3.5, sigma = 0.1 }
[[search.contacts]]
angle = { atoms = ["O1", "S", "O2"], angle = 109.5, sigma = 3 }
[[search.contacts]]
torsion = { atoms = ["C1", "C2", "C3", "C4"], torsion = 180, sigma = 10 }
[[search.contacts]]
coordination = { atom = "Pb", to = ["O1", "O2"], number = 8, sigma = 0.5 }
[[search.contacts]]
valences = { charges = { Pb = 2, S = 6, O = -2 }, table = "bvparm.cif", sigma = 1 }   # or pairs = ["Pb2+ O2- 2.112 0.37"]
[[search.contacts]]
repulsion = { charges = { Pb = 2, S = 6, O = -2 }, reach = 3.2, sigma = 1 }
```

What counts is the mean of (deviation/σ)². `weights = { valences = 0.5 }` in the options sets the kinds of contacts against
one another, `contact_weight` all of them against the data. Angles and torsions go by the nearest images; a torsion is positive
when the last bond is turned clockwise from the first, seen along the middle one. The coordination number is the effective one,
in which a farther neighbour counts for less (Hoppe, 1979). Leave valence sums a `sigma` of about 1: a tight one keeps most runs
from finding the structure. `repulsion` keeps ions of like charge apart: for each atom the sum of
q₁q₂·(1/d − 1/reach) over its neighbours within `reach` (up to 4.5 Å) is held to 0, `sigma` in e²/Å.

How a run anneals is set in `options`. Temperature n is `first_temperature` · `cooling`ⁿ⁻¹; with a first temperature of 0
only moves for the better are taken. `start = "present"` begins at the values of the project in place of random ones. The
steps begin at half the way between the limits, or for a parameter named in `steps = { "A/Pb/x" = 0.02 }` at that much, and
follow the share of the moves taken unless `fixed_steps = true`. A run ends after `temperatures`, when all steps are below
`last_step` (0.01) of the way between the limits, or where no more than the share `least_accepted` of the moves is taken;
the first `settling` cycles of a temperature do not count in that share. `trials = 5000` takes that many random structures in
place of annealing and refines the best one of each run.

`sums = [{ sum = { "A/O1/x" = 1, "A/O2/x" = -2 }, value = 0.11, sigma = 0.001 }]` in the options holds linear sums of
parameters that move by themselves, each like a contact. They come with the solution as restraints.

With `profile = true` a structure is compared with every point of the pattern in place of the intensities, while the
background, the peak shapes and the other phases stay as the Le Bail fit left them. That is slower, but nothing is grouped or
left out where reflections overlap. The misfit is then χ² of the profile over that without the phase.

A pattern that is a list of a crystal needs no Le Bail fit: its intensities are taken as they are, with twins, λ/2 and
the `transmission` of a white beam but without extinction, which only a search for moments with `atoms = true` follows.
The share of λ/2 stays at its value in every search: refine it afterwards. One of a powder is not taken; it needs `intensities`.

One structure can be searched for that explains several patterns, of powders and crystals, X-rays and neutrons:

```toml
[search]
pattern = "x-rays"
[[search.beside]]                             # one for each further pattern
pattern = "neutrons"
weight = 0.5                                  # 1 without it, as for the pattern of [search]
profile = true                                # also intensities, points, overlap, cost and scale, each for this pattern alone
```

The cost is the mean of those of the patterns by these weights. Each of them is about 1 for a structure that explains nothing,
whatever the number of points or reflections, so at equal weights a pattern with many points does not outvote one with few. The contacts
count once. The result tells the cost of each pattern too: one that stays high while the others are low speaks against
the structure or that pattern. Search for moments with several patterns in the same way; one of X-rays needs
`atoms = true` there. The extinction of each crystal is then searched where it has limits, as `n/A/extinction` for
that of the pattern `n`, and one without them stays at its value. The patterns with lines are fitted by Le Bail together, by
`[[stage]]` too, and those that are lists are left out of this. All this goes beyond FullProf, which searches with one pattern, and was checked on synthetic data only.

Some lists give reflections that were not observed as a value about 0 with a tiny σ. While the model is rough such lines
outweigh all others and lead the search astray; `equal = true` in `overlap` then lets every intensity count alike.

With several phases or patterns, `phase` and `pattern` name the one meant. The file `intensities` has a title, the
Fortran format of h, k, l, value and σ, and a line with the wavelength, 0 for |F|² or 1 for |F|, and 0 for a crystal or 2
for a powder; 1 there means that the values of overlapping reflections are sums of |F|. The line of a monochromator that a
powder list may have after it is used; a μR is refused. `points` is the `.spr` file that
FullProf writes with such a list: every point of the profile as a sum over the reflections of the list. A search for
moments takes it too, over the list that the pattern itself is. An input with
such a file needs no `[data]`, but then there is nothing to save, fit or plot. A saved project has no `[search]`;
`--settings FILE` gives its fields.

With `[search.moments]` the atoms stay, and the moments of the phase are searched in the same way: those of single atoms,
the amplitudes of basis vectors, at several waves, with domains, and with the preferred orientation, form factors and
polarization that the project has.

```toml
[search]
limits = { "A/Mn/mz" = [0, 5] }               # fixed and periodic too, by the names of the parameters
[search.moments]
largest = 4                                   # μB: components and amplitudes without limits are searched from −4 to 4
scale = "kept"                                # that of the project; "fitted": the best one for each trial
either = [["A/Mn/mx", "A/Mn/ix"], ["A/Mn/mz", "A/Mn/iz"]]   # of each pair one is 0, and the runs find which
```

Intensities of moments alone tell their size only with a known scale, so refine it with the nuclear reflections first. Without
`scale` it is fitted if some of the intensities are of nuclei, and kept if not. `either` is for coefficients that are purely real or
purely imaginary. A powder pattern leaves much open, such as moments all turned about together: solutions that explain it equally
well are named. The moments are searched by their components along the axes; one given by size and angles gets its size and
angles back, but none of these can be tied. A file of `intensities` is for atoms only. A pattern of flipping ratios gives the
moments too, by the mean absolute deviation unless `cost = "squares"`; the atoms have to stay.

The shares of magnetic domains stay as they are, unless `shares = true` in `[search.moments]`: then `<phase>/domain2`, `…3` move
with the moments, in 0 to 1 or their `limits`, and never make the first share negative. Shares in `fixed` stay. Data that do
not tell the domains apart, as those of opposite moments do not, are named in the warnings, and so are solutions that differ only
in which domain is called the first. This goes beyond FullProf, whose search holds the shares, and was checked on
synthetic data only.

`atoms = true` in `[search.moments]` moves the atoms in the same runs, for a structure of which neither the positions nor the moments are known:

```toml
[search]
limits = { "A/Mn1/z" = [0, 0.5], "A/Mn/mz" = [0, 5] }
moments = { atoms = true }
```

Then `[[search.contacts]]`, `around` and `[[search.bodies]]` count too, `same_within` is in Å again, and what is known already
is held by `fixed`. The extinction of a single crystal is searched as well where `limits` or the project give it two limits, and stays at its value
if not; that of Sabine is left out with a warning. Without `atoms` none of these has a use.

With `[search.waves]` the average structure and the wave vector stay, and the waves of a `modulated` phase are searched: of positions, occupancies and
moments, and the crenels. Give the phase the waves that it may have, with coefficients 0, and take the satellites into the data:

```toml
[search]
limits = { "A/Mn1/x_c1" = [0, 0.05] }         # fixed and periodic too, by the names of the coefficients
[search.waves]
shift = 0.03                                  # of the cell edge: waves of positions without limits are searched from −0.03 to 0.03
occupancy = 0.4                               # of occupancies
moment = 4                                    # of moments, μB
scale = "kept"                                # that of the project; "fitted": the best one for each trial
same_within = 0.1                             # runs are one solution where no coefficient differs by more than this part of its range
```

Left out these are 0.05, 0.5, 10, fitted if some of the intensities are of main reflections, and 0.1. A crenel is searched over the whole period; waves of
displacement parameters stay, unless they have `limits`. The cost is as above, over one pattern with a Le Bail fit, by `profile = true` too, or one that is itself a
list. Descriptions that differ only by the origin along the fourth axis, or the axes of further wave vectors, are one solution; with
several of them a trial takes much longer. **No distance between atoms is looked at**, so check
the shortest ones after it. The moments of a phase without `modulated` waves are for `[search.moments]`. FullProf has no such search; this one was checked on synthetic data only.

Runs that end at the same structure, whatever its origin or hand, are one solution. A solution that several runs find is
one to believe; if only one run found the best, the exit code is 2. `--save` takes the best over, or `--take N` the N-th,
as one step of the history, and the phase gets the scale that fits. `nearest`, `angle` and `torsion` contacts become restraints, in place of those
of a solution taken before; your own stay, unless they are of the same distance. What the Le Bail stages refined of the
cell, the zero and the displacement comes along. The positions stay fixed until a stage frees them:
`hrpd rietveld solved.h5 --stages FILE` takes a TOML file with only `[[stage]]`.

Over MCP `search` starts it and `take_solution` takes a solution over. The stages are not run there: do that with `refine`
first, else the intensities come from a profile that does not fit. `open_project` returns the `[search]` of an input as the
arguments for the tool, and in the window it fills the form. Without `[data]` a solution taken over is kept only by writing out its structure.

The solutions of a search are kept until the next search, so the second can be taken after the first was refined. A saved
project does not have them: take over what you want to keep, `list_snapshots` and History lead back to it.

Undo and Redo (Ctrl+Z, Ctrl+Shift+Z; over MCP `undo` and `redo`) take back and bring back all that one call or one click
changed. They only add snapshots: nothing leaves the history, and it still works after saving and opening the project. What New or an
input file makes is the start, which Undo does not go behind.

The intensities of a Le Bail fit belong to the snapshot it made: they are saved, and undo comes back to them. A change of the
model starts without them. Refined scales, atoms and whatever else only the intensities determine are held during the fit, which
says so, and are refined again by the Rietveld fit after it.

In the window "Search for a structure" in the menu Tools does the same: choose phase and pattern and start it. It draws each
solution and warns when one run alone found the best. The solution is one step in History, and a button then frees its positions.

A saved project is JSON with the data, the CIF texts and the whole history. It has a format version, and one from a
newer version is refused. Saving replaces the old file only when the new one is complete.

A program on top of `hrpd-project` sends `Command`s, which serde reads and writes, to `Project::execute`. `Refine`,
`Sequence` and `Search` start a job with progress and cancel, one at a time; every result names the snapshot it belongs to.

Rebin mythen-reduce data to 0.010° before refining: at 0.003° neighbouring bins of a merged 4B pattern
correlate by 0.4 and the esds are too small by a factor of about 1.3; at 0.010° the correlation is 0.07.

Exit code 0 is converged (of a sequence: every file accepted; of a search: the best solution found more than once), 2 is any other refinement status, 1 is an error. A converged fit also
ends with 2 and `NOT A SOLUTION` when the peaks leave more than half of the misfit of the bare
background: the cell, the zero or the structure is wrong. `unexplained` prints that share.

Known limits:

- The axial profile (Finger, Cox and Jephcoat) covers the diffracted beam only. Without Soller slits
  that limit the incident beam, as on the SRM 660c diffractometer, `a` comes out about
  0.00017 Å high; simulation assigns 0.00013 Å of it to the incident beam.
- The axial profile is accurate to 0.1 % of the peak height only while its span at the lowest line is
  below 24 times the FWHM. A refinement above that prints a warning.
- Esds assume independent bins and are not scaled for correlation.
- mythen-reduce shifts single lines by about 0.05–0.1 mdeg, depending on where its grid starts. In the
  simulated 4B pattern this moves `a` by about ±1 ppm, over ten times the esd.
- Brindley's correction depends on particle sizes that are rarely known. In the CPD round robin mixture 2 widths
  for each phase bring all weight fractions within the limits, with or without it. The correction alone brings
  corundum within them and puts brucite 0.4 wt% below.
- Where U, V, W leave no Gaussian width at some angle a refinement can creep: 65 iterations for one PbSO4
  case, which was within 0.02 esd of the end after 13. One that is within 0.05 esd of the end ends as
  converged when 15 iterations have not brought more than that.
- PbSO4 (Hill 1992) with neutrons: O2 x and O3 y end up to 0.0002 outside the range of the round robin,
  0.4 to 2 esd, alone and together with the X-rays.
- NdB4 on WISH (time of flight, four banks): `a` is 0.56 % above the published single crystal, where 0.5 % was
  allowed. Another published sample has the refined `a` within 0.03 %. The size ratio of the CeO2 round robin is
  0.774, where 0.84 ± 0.05 was allowed.
- Bins wider than three times the narrowest FWHM are refused.
- The wavelengths of a list in a white beam are not refined. Flipping ratios
  are of one magnetic phase that is not in superspace, in lists of crystals or powder lines; powder patterns know no polarized beam. The moment
  search and the map of the moments take no ratios of a powder.
- The extinction of Becker and Coppens has one path for all reflections: paths of their own in a list are not read.
- Le Bail intensities cannot be negative. Many reflections near zero bias the cell and the widths by up
  to 0.5 esd; a refinement with intensities held at zero prints a warning. A reflection centred up to one of its widths outside the data takes part, with a pulse one width beyond where 1 % of its
  decay is left; those further out are
  left out with their tails, so end the data between lines.
- Where the data begin or end within a line, its Le Bail intensity comes from the part inside alone. A peak shape that does
  not describe the line then gives another intensity than the whole line would, by more than the esd says: on neutron
  times of flight with χ² = 2.2, up to 4 % of the highest peak at the first points, and 0.03 % once the shape is right.

MIT OR Apache-2.0.
