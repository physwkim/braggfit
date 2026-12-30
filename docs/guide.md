# BraggFit user guide

This guide takes you from a fresh copy of BraggFit to refinements of your own data. It is written for people who know
powder diffraction and have used FullProf or GSAS-II. The [reference pages](reference/README.md) in
`docs/reference` list every option. The guide shows the usual way through. It is also there as a [PDF](guide.pdf).

The commands are meant to be typed in order, in the folder of the repository. The outputs are real; `[...]` marks
lines left out here.

## 1. What BraggFit does, and how to build it

BraggFit refines structures against powder patterns by the Rietveld method. It also does Le Bail fits, finds peaks,
cells, atom positions and magnetic moments, and runs a model through a series of files. There are two programs over the
same code: `braggfit-gui`, a window, and `braggfit`, for the command line.

It works on **merged patterns only**: a list of angle, intensity and, if you have it, σ. It does not read detector
images, does not merge the modules or scans of a detector, and does not correct raw counts for dead time or
efficiency. Do that first, with the program of your beamline.

To build it you need:

- Rust 1.101 or newer
- a C compiler, such as `gcc`

```sh
cargo build --release --features gui
export PATH=$PWD/target/release:$PATH
braggfit --version
```
```text
braggfit 0.2.0
```

The command line needs nothing else. The window loads some system libraries when it starts. A Linux desktop normally
has them; a bare server does not. On Debian and Ubuntu the packages are `libxkbcommon0`, `libxkbcommon-x11-0`,
`libwayland-client0`, `libwayland-egl1`, `libx11-6`, `libx11-xcb1`, `libxcb1`, `libxcursor1`, `libxi6`,
`libfontconfig1`, `libdbus-1-3`, and `libvulkan1` or `libegl1` with a driver for your graphics card. The file dialogs
come from the desktop portal (`xdg-desktop-portal`).

The first example uses a public pattern of NIST SRM 660c, LaB6. This script downloads it into `data/nist660c/`. It
needs `curl` and `python3`.

```sh
scripts/fetch-nist-660c.sh
```

## 2. A first refinement in the window

```sh window
braggfit-gui examples/lab6.toml
```

![The window with the LaB6 example open and step 3 chosen](guide/opened.png)

The points are the data, the line is the pattern of the model as it stands now. Below are the marks of the reflections
and the difference. Nothing is refined yet: the line at the top says "Not refined yet".

**The steps on the left** are the order in which one usually works. Click the name of a step to see its parameters on
the right. Tick the box beside the name to refine what a first fit normally refines there. That is not always
everything: the box of "7 Atoms" leaves the occupancies, for example. Single parameters have boxes of their own on the
right, and "Refine all" there frees the whole step.

**Refine by hand.** Tick "3 Scale, bkg" and press "Refine" (Ctrl+R). Then tick the next step and press "Refine" again.
With this example Rwp goes down like this:

| after ticking | 3 Scale, bkg | 5 Cell | 4 Zero | 6 Widths | 7 Atoms |
|---|---|---|---|---|---|
| Rwp % | 27.93 | 26.77 | 16.91 | 10.71 | 10.60 |

**Or run the stages.** This input file brings its own order of refinement. Open the example again, press "Stages" and
choose "All in order". The six stages end at Rwp 8.70 %, because they also free the asymmetry of the peaks. The button
is there only when the input file has stages.

![The result after all stages, with the drawer Result open](guide/result.png)

**Read the result.** Press "Result" at the bottom, or Ctrl+J.

- The line at the top says whether the fit converged and how many problems there are. Read them first. Here U, V and W
  ended at a bound and U and V are strongly correlated. Section 5 tells what to do.
- "Agreement" has Rwp, Rp, Rexp and Chi2.
- "Refined values" has every value with its esd.
- "Phases" has the Bragg R of each phase, and the weight fraction where there are several.
- "Worst regions" lists where the misfit is. Click one and the plot goes there.

**Go back.** Ctrl+Z undoes a step, Ctrl+Shift+Z does it again. "History" at the bottom lists every fit; "Go back to
it" returns to one.

**Save.** "Save as…" writes a project with the data, the structure and the whole history in one file. End the name in
`.h5` or `.json`. "Save" writes to the same file again.

**Export.** The menu "Export" has, among others, "Report…", "CIF of LaB6 in pattern…", "Plot image…", "Curves of
pattern…" and "Reflections of pattern…". "Archive or structure report…" writes one CIF with the data, the curves and
the bond lengths for a journal.

## 3. The same from the command line

```sh
braggfit rietveld examples/lab6.toml --save lab6.h5
```

The output has one block for each stage. This is the last:

```text
[...]
== stage 6 of 6
status: converged
iterations: 8
at bound: pattern/U = -0.00006079: the condition on pattern/U and pattern/V and pattern/W: a step further, U, V, W, X, Y give no positive peak width at 2θ = 150.91°
[...]
unresolved correlation: pattern/U / pattern/V
Rp 7.262%  Rwp 8.700%  Rexp 4.634%  chi2 3.524  unexplained 0.7%  (5332 points, 20 free)
[...]
pattern: Bragg R of LaB6 3.038%  R(F) 1.666%  share of the intensity 100.000%
pattern: without background: Rp 7.76%  Rwp 9.66%  Rexp 5.15%  (5332 points)
[...]
LaB6/B/uiso                        0.00730366  esd 1.754e-4
LaB6/B/x                           0.19768101  esd 2.541e-4
LaB6/La/uiso                       0.00561461  esd 4.504e-5
LaB6/a                             4.15694558  esd 2.592e-6
[...]
phase LaB6: cell 4.156946 4.156946 4.156946 90.000000 90.000000 90.000000
  La     La  x 0.000000 y 0.000000 z 0.000000 occ 1.0000 uiso 0.00561
  B      B   x 0.197681 y 0.500000 z 0.500000 occ 1.0000 uiso 0.00730
```

The file `lab6.h5` is a project. The window opens it, and every command takes it as input:

```sh
braggfit params lab6.h5
braggfit correlations lab6.h5
braggfit cif lab6.h5 --out lab6.cif
braggfit archive lab6.h5 --out lab6-report.html
```

`params` lists every parameter with its name, its value and whether it is fixed, free or tied. These names are what
you write in an input file. `archive` writes a report if the name ends in `.html` or `.tex`, and otherwise one CIF
with everything.

The exit code tells a script how it went: 0 for a converged fit, 2 for a fit that did not converge or is not a
solution, 1 for an error.

## 4. Your own data

### In the window: New…

"New…" (Ctrl+N) opens a form. Go through it from the top.

![The form for a new refinement, filled in for a capillary](guide/new.png)

1. "Choose data files…" and "Choose CIF files…". One CIF makes one phase.
2. "Weights" appears only if the data have no σ. Take "σ = √I, for raw counts" only for counts that were not scaled or
   averaged.
3. "Wavelength (Å)" and "Radiation". "From file…" reads an instrument file (`.instprm`, `.prm`, `.irf`).
4. "Polarization": a "Fraction", the angle of a "Monochromator", or "Data are corrected".
5. "Sampling: one point is" "the intensity at its 2θ" for a step scan, or "the mean of a bin" for data that were put
   into bins. This changes the calculated peak shape, so do not guess.
6. "Geometry": "Capillary" or "Flat plate". "Flat plate" means the symmetric one, where specimen and detector turn
   together.
7. "Axial divergence", "Detector radius (mm)", "Capillary radius (mm)" and "Absorption µ (1/cm)" may stay empty. The
   form then says what cannot be calculated.

What is still needed stands after "Missing:". Then press "Create". The start values of the widths are taken from the
data, and only the scale and the background are free. Press "Refine" at once and then go on with the steps.

### The input file, line by line

The same can be written as a text file. Make a folder and copy a structure into it:

```sh
mkdir -p try
cp examples/LaB6.cif try/
```

Save this as `try/capillary.toml`. All numbers are made-up round values, not those of a real instrument.

```toml
# try/capillary.toml
[data]
file = "capillary.xye"
sampling = { bin_width = 0.010 }

[instrument]
wavelength = 0.62
polarization = "corrected"
axial = [0.001, 0.001]
[model]
background_terms = 6
[[phase]]
name = "LaB6"
cif = "LaB6.cif"
[specimen.capillary]
mu_r = 0.6

[[stage]]
free = ["LaB6/scale", "pattern/background/*"]
[[stage]]
free = ["LaB6/a", "pattern/zero"]
[[stage]]
free = ["pattern/W", "pattern/X"]
[[stage]]
free = ["LaB6/La/uiso", "LaB6/B/uiso", "LaB6/B/x"]

[parameters]
"pattern/W" = 1e-4
"pattern/X" = 0.005
```

| line | meaning |
|---|---|
| `file` | The data. Paths start at the folder of the input file. |
| `sampling` | `"point"` or `{ bin_width = … }`, see below. It has no default. |
| `wavelength` | In Å. For a tube with several lines write `[[instrument.line]]` blocks, as in `examples/lab6.toml`. |
| `polarization` | `"corrected"` if the data hold no polarization any more, else the fraction. `0.5` is an unpolarized beam without a monochromator. |
| `axial` | S/L and H/L: half the height of the specimen and of the receiving slit, over the radius. They make the low-angle peaks asymmetric. |
| `background_terms` | Terms of the background polynomial. |
| `[[phase]]` | A name of your choice and a CIF. One block for each phase. `anomalous = "table"` in it adds f′ and f″; without it the program prints a note. |
| `[specimen.capillary]` | The absorption correction, see below. |
| `[[stage]]` | What becomes free in this stage. What was free before stays free. `*` stands for anything. |
| `[parameters]` | Start values, by the names that `braggfit params` lists. Longer forms: `{ value = 0.01, min = 0, max = 0.1 }`, `{ tie = "pattern/S_L" }`. |

So that anybody can run this example, its data are simulated. `sed` makes the specimen from the same file: it takes out
`[data]` and puts in the values that the refinement has to find.

```sh
sed -e '/^\[data\]/,/^$/d' -e '/^"pattern\/X"/c "pattern/X" = 0.01\n"pattern/zero" = 0.003\n"pattern/background/0" = 1e6\n"LaB6/scale" = 1\n"LaB6/a" = 4.157' try/capillary.toml > try/truth-capillary.toml
braggfit simulate try/truth-capillary.toml --from 7 --to 70 --step 0.01 --counts 50000 --out try/capillary.xye
braggfit rietveld try/capillary.toml --save try/capillary.h5
```
```text
[...]
== stage 4 of 4
status: converged
iterations: 2
Rp 1.709%  Rwp 2.195%  Rexp 2.245%  chi2 0.957  unexplained 0.0%  (6301 points, 14 free)
[...]
LaB6/B/uiso                        0.00354029  esd 4.099e-4
LaB6/B/x                           0.19759427  esd 4.554e-4
LaB6/La/uiso                       0.00445926  esd 5.111e-5
LaB6/a                             4.15700916  esd 5.686e-6
LaB6/scale                         0.99954834  esd 1.727e-3
pattern/W                          0.00009199  esd 8.117e-7
pattern/X                          0.01001953  esd 8.703e-5
[...]
pattern/zero                       0.00303434  esd 3.594e-5
[...]
```

The cell, the zero and the atoms come back as they were put in, within two esds. W does not: it is lower by 0.000008.
That is the next subject.

### `sampling`: points or bins

- `"point"`: the detector stood at each angle, so each number is the height of the pattern there. This is a step scan.
- `{ bin_width = 0.010 }`: the counts between two angles were averaged. Reduction programs for strip detectors, such
  as mythen-reduce, write this. BraggFit averages the model over the same bins.

**The program cannot find out for you.** Averaging makes a peak wider, and W takes that up. `braggfit simulate` wrote
heights in the example above, and the refinement took them for bins 0.010° wide, so W came out too low by 0.010²/12 =
0.000008. Rwp did not show it. In your own data the wrong choice falsifies the widths, and with them size and strain.

**The bin width must be the spacing of the data.** A wider bin is refused: `a bin width of 0.02 ° does
not fit points 0.010000 ° apart at 7 °`. A narrower one is accepted with a warning, because it is right only where the
detector sees no more than that at each point.

### `weighting`

If the file has a third column, it is σ, and you need no `weighting`. For raw counts in two columns write `weighting =
"sqrt"` in `[data]`. `"unit"` gives every point the same weight, and then Rexp and chi2 say nothing about counting
noise. `"likelihood"` treats raw counts by Poisson statistics; it is meant for very few counts.

### Formats

Two or three columns, with or without title lines, always work: 2θ, intensity, σ. BraggFit also reads GSAS (`.fxye`,
`.gsa`, `.raw`), PANalytical (`.xrdml`, `.udf`, `.csv`), Bruker (`.uxd`), Rigaku (`.ras`), Sietronics (`.cpi`), Fit2D
(`.chi`), RIETAN, powder CIF, files that begin with the first angle, the step and the last, and NXazint1d HDF5. The page
[Patterns and other data](reference/data.md) has the details.

To leave out a region write `excluded = [[20.0, 21.5]]` in `[data]`, or press "exclude" above the plot and drag.

### A capillary with mythen-reduce data (PAL 4B)

> The repository shows this with **simulated 4B patterns only**. No real 4B pattern has been validated. Check your
> first results against a standard.

- **Wavelength**: one line. Take the refined value of your last standard. BraggFit ships no instrument file.
- **Polarization**: `"corrected"` if mythen-reduce was told to correct it. If not, give the fraction.
- **Bins**: mythen-reduce averages over bins as wide as its step, so `sampling = { bin_width = … }` with that step.
  Let it write 0.010°. At 0.003° neighbouring bins share counts, and the esds are too small by a factor of about 1.3.
- **Absorption**: `mu_r` is the absorption coefficient of the packed powder times the radius of the capillary. It
  stays fixed. Over a limited range of angles the scale and the displacement parameters imitate it, so a wrong value
  gives wrong uiso, not a bad Rwp.
- **Specimen off the axis**: `pattern/zero` comes first. If you know the detector radius, `radius_mm = …` in
  `[instrument]` and `offset = true` under `[specimen.capillary]` add `pattern/offset_across` and
  `pattern/offset_along`, in mm. Do not free all three at once unless the data go to high angles.

BraggFit calculates μR. For a powder that fills 60 % of a capillary with a radius of 0.1 mm:

```sh
braggfit calculator matter LaB6 --cell "4.157 4.157 4.157 90 90 90" --units 1 --wavelength 0.62 --packing 0.6 --radius 0.1
```
```text
mass     203.7650 g/mol
volume   71.8357 Å³ for a formula unit
density  4.7102 g/cm³
F(000)   87.00 electrons
X-rays: absorption 95.4804 cm⁻¹, 20.2710 cm²/g, μR 0.5729; scattering left out
[...]
```

In the window this is Tools ▸ "Calculator". For an existing project add the correction in step "1 Data": "Add
correction" ▸ "Absorption in a capillary".

### A flat plate where only 2θ moves (PAL 9B)

> The repository shows this geometry with **simulated data only**. No real 9B pattern is in it.

In the usual flat-plate geometry the plate turns with the detector. If the plate stands still at an angle α to the
beam and only the detector moves, two things change: the absorption depends on the angle, and a plate that is too high
or too low shifts the lines by another law. Tell BraggFit so:

```toml
# try/plate.toml
[data]
file = "plate.xye"
sampling = "point"

[instrument]
wavelength = 1.54
polarization = 0.95
radius_mm = 1000
axial = [0.01, 0.01]
[model]
background_terms = 6
[[phase]]
name = "LaB6"
cif = "LaB6.cif"
[specimen.fixed_incidence]
incidence = 5
offset = true

[[stage]]
free = ["LaB6/scale", "pattern/background/*"]
[[stage]]
free = ["LaB6/a", "pattern/offset_along"]
[[stage]]
free = ["pattern/W", "pattern/X"]
[[stage]]
free = ["LaB6/La/uiso", "LaB6/B/uiso", "LaB6/B/x"]

[parameters]
"pattern/W" = 4e-4
"pattern/X" = 0.005
```

- `incidence` is α in degrees. The correction is for an opaque plate.
- `offset = true` adds `pattern/offset_across` and `pattern/offset_along`: the shift of the specimen across and along
  the beam in mm. It needs `radius_mm`. If the plate is too high or too low, the beam meets it further along
  its path or nearer, which is `offset_along`.
- There is no `pattern/displacement` here: its law is that of the symmetric geometry. An input that names it runs
  without it, with a note.
- In the window: create the project as "Flat plate", then in step "1 Data" choose "Add correction" ▸ "Plate under a
  fixed beam".

The data are made as before, for a beam that meets the plate 0.3 mm further along its path:

```sh
sed -e '/^\[data\]/,/^$/d' -e '/^"pattern\/X"/c "pattern/X" = 0.01\n"pattern/offset_along" = 0.3\n"pattern/background/0" = 1e6\n"LaB6/scale" = 1\n"LaB6/a" = 4.157' try/plate.toml > try/truth-plate.toml
braggfit simulate try/truth-plate.toml --from 15 --to 125 --step 0.01 --counts 50000 --out try/plate.xye
braggfit rietveld try/plate.toml --save try/plate.h5
```
```text
[...]
Rp 1.204%  Rwp 1.529%  Rexp 1.547%  chi2 0.976  unexplained 0.0%  (11001 points, 14 free)
[...]
LaB6/B/uiso                        0.00344330  esd 5.562e-4
LaB6/B/x                           0.19757892  esd 3.874e-4
LaB6/La/uiso                       0.00451973  esd 7.840e-5
LaB6/a                             4.15699994  esd 3.999e-6
[...]
pattern/offset_along               0.29994893  esd 1.700e-3
[...]
```

The same data refined as a symmetric plate also converge. This makes that input and runs it:

```sh
sed -e '/^\[specimen/,/^offset/d' -e 's/offset_along/displacement/' try/plate.toml > try/wrong.toml
braggfit rietveld try/wrong.toml
```
```text
[...]
status: converged
[...]
Rp 1.413%  Rwp 2.013%  Rexp 1.547%  chi2 1.692  unexplained 0.7%  (11001 points, 14 free)
[...]
LaB6/B/uiso                        0.00004462  esd 5.675e-4
LaB6/B/x                           0.20184751  esd 3.803e-4
LaB6/La/uiso                       0.00128171  esd 7.715e-5
LaB6/a                             4.15737823  esd 2.272e-6
[...]
```

Rwp of 2.0 % looks good, but the cell is 90 ppm too long, which is more than 100 esds, and the uiso are far too small.
A wrong geometry hides in the cell and the displacement parameters.

## 5. What to refine first, and what to do when a fit goes wrong

### A good order

1. Scale and background.
2. Cell, with **one** of zero, displacement or offset.
3. W, then X and Y, then U and V. With a known instrument keep its values and refine what the specimen adds.
4. The asymmetry (`pattern/S_L`, with `H_L` tied to it), on a standard. Then keep it.
5. Coordinates, then uiso of the heavy atoms, then of the light ones.
6. Occupancies and preferred orientation last, and only if there is a reason.

Before step 5 it pays to run a Le Bail fit of the same data (section 6). It shows how good the fit can become with
these widths and this cell. If the Rietveld fit is much worse than that, the structure is at fault. If both are bad,
the widths, the cell or a second phase are.

### Reading the numbers

| | |
|---|---|
| Rexp | What counting noise alone would give. It is only right if σ is right. |
| Rwp | The weighted misfit. A high background makes it small, so also read the line "without background". |
| chi2 | (Rwp/Rexp)². Near 1 the misfit is noise. Well below 1, σ is too large or was guessed. |
| unexplained | The share of the peaks that the model does not describe, 0 to 100 %. |
| Bragg R | The misfit of the intensities of one phase. It judges the structure better than Rwp does. |
| Durbin-Watson d | Near 2 for noise. Near 0, neighbouring points are off on the same side: a systematic misfit. |

**esds** are what counting noise does to a value, and nothing more. They are not multiplied by chi2. They do not hold
errors of the wavelength, the geometry or the peak shape. In the plate example above the cell was wrong by more than
100 of them.

### Messages and what to do

**`status: NOT CONVERGED (max_iterations)`**

```sh exit=2
sed 's/max_iterations = 200/max_iterations = 2/' examples/lab6.toml > try/max.toml
braggfit rietveld try/max.toml
```
```text
[...]
status: NOT CONVERGED (max_iterations)
iterations: 2
[...]
the project keeps the values from before this stage
```

The later stages do not run, and the values from before are kept. Raise `max_iterations` ("most iterations" in step "1
Data") if Rwp was still falling. If it was not, free fewer parameters at once or start closer. In the window "Show the
refinement that was not kept" shows where it went, and "Fix the last freed parameters" fixes those of the last step
again.

**`status: NOT CONVERGED (the scale of every phase went to 0, …)`** and **`NOT A SOLUTION`**

Here the cell starts at 4.25 Å instead of 4.156:

```sh exit=2
sed 's/^\[parameters\]/&\n"LaB6\/a" = { value = 4.25 }/' examples/lab6.toml > try/cell.toml
braggfit rietveld try/cell.toml
```
```text
[...]
status: NOT CONVERGED (the scale of every phase went to 0, which leaves no calculated peaks; check the cell, the zero, the widths and the structure)
[...]
Rp 90.309%  Rwp 86.119%  Rexp 4.640%  chi2 344.530  unexplained 100.0%  (5332 points, 8 free)
[...]
the project keeps the values from before this stage
```

The calculated peaks do not touch the measured ones, so the program has nothing to follow. `NOT A SOLUTION` is the
milder case: the fit converged, but most of the peaks are not described. Look at the plot and correct the cell or the
zero by hand. The lines must overlap at the start. If the cell is unknown, find it (section 6).

**`at bound: …`** A value ran into a limit. The message says which. Three common cases:

- *Widths*: "a step further, U, V, W, X, Y give no positive peak width". The data do not need all five. Fix V or U, or
  start from the values of a standard. The SRM 660c example ends like this: do not use U, V and W of such a fit for
  another one.
- *uiso at 0*: look at absorption, polarization and geometry first, then at the element and the occupancy.
- *Scale at 0*: the phase is not there, or the lines do not overlap.

**`warning: … is held at …, without an esd: the data do not determine it; fix it`** Do as it says: fix that parameter.

**`unresolved correlation: pattern/U / pattern/V`** The data see only a combination of the two. Fix one of them, or
tie them. `braggfit correlations lab6.h5` lists the strong ones of a saved fit, −0.996 for these two.
A high correlation of the cell with zero or displacement is normal. More data at high angles lower it.

**`error: unknown parameter …`** A name in `[parameters]` or `[[stage]]` is misspelt. All names are
checked before the first fit. `braggfit params` on the input lists the right ones.

**"Converged", but the plot is bad.** Converged means only that no small step makes the fit better. Look at Rwp,
the plot and "Worst regions". Often a second phase, the widths or the background are behind it.

## 6. More tasks

### Le Bail fit

A Le Bail fit needs a cell and a space group, but no atoms. Each reflection takes the intensity that fits. The input
is the same as for a Rietveld fit, without stages for the scale and the atoms. In the window choose "Le Bail" in the
box that says "Rietveld".

```sh
braggfit lebail examples/lab6-lebail.toml
```
```text
[...]
Rp 6.513%  Rwp 7.826%  Rexp 4.623%  chi2 2.865  unexplained 0.5%  (5332 points, 46 free)
[...]
LaB6/a                             4.15694455  esd 2.528e-6
[...]
```

The Rietveld fit of the same data ended at 8.70 %, so most of its misfit comes from the peak shape and not from the
structure.

### Several phases and weight fractions

Write one `[[phase]]` for each phase, or press "+ Phase" in the window. The weight fractions come out by themselves.
This example makes a mixture of LaB6 and silicon (made-up values):

```
# try/Si.cif
data_Si
_cell_length_a 5.431 _cell_length_b 5.431 _cell_length_c 5.431
_cell_angle_alpha 90 _cell_angle_beta 90 _cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F d -3 m :2'
loop_ _atom_site_label _atom_site_type_symbol _atom_site_fract_x _atom_site_fract_y
_atom_site_fract_z _atom_site_occupancy _atom_site_U_iso_or_equiv
Si Si 0.125 0.125 0.125 1.0 0.006
```

```toml
# try/mixture.toml
[data]
file = "mixture.xye"
sampling = "point"

[instrument]
wavelength = 1.5406
polarization = 0.5
[model]
background_terms = 4
[[phase]]
name = "LaB6"
cif = "LaB6.cif"
[[phase]]
name = "Si"
cif = "Si.cif"
[[stage]]
free = ["*/scale", "pattern/background/*"]
[[stage]]
free = ["*/a", "pattern/zero"]
[[stage]]
free = ["pattern/W", "pattern/X"]

[parameters]
"pattern/W" = 0.002
"pattern/X" = 0.02
```

```sh
sed -e '/^\[data\]/,/^$/d' -e '/^"pattern\/X"/c "pattern/X" = 0.03\n"pattern/background/0" = 1e6\n"LaB6/scale" = 1\n"Si/scale" = 0.6' try/mixture.toml > try/truth-mixture.toml
braggfit simulate try/truth-mixture.toml --from 15 --to 120 --step 0.02 --counts 20000 --out try/mixture.xye
braggfit rietveld try/mixture.toml --save try/mixture.h5
```
```text
[...]
weight fraction LaB6              40.448%  esd 0.112
weight fraction Si                59.552%  esd 0.112
[...]
```

![The mixture in the window, with the marks of both phases and the weight fractions](guide/mixture.png)

The fractions add up to 100 % of the crystalline phases in the model. An amorphous part or a phase you did not find is
not in them. Mixtures of phases that absorb very differently need a correction for the grain size (microabsorption);
see [weight fractions](reference/phases.md#weight-fractions).

### A series of files

One model runs through many files, each fit starting from the last good one:

```sh
braggfit sequence lab6.h5 data/nist660c/100a.xye data/nist660c/200a.xye data/nist660c/300a.xye --table series.csv
```
```text
[...]
1 of 3  data/nist660c/100a.xye: accepted  Rp 7.262%  Rwp 8.700%  Rexp 4.634%  chi2 3.524  unexplained 0.7%  (5332 points, 20 free)
[...]
LaB6/a: mean 4.1569542(15) (Chi2 8.35), lowest 4.156946 in file 1, highest 4.156959 in file 3, slope 0.000007(2) (Chi2 3.36) by file number
[...]
```

`series.csv` has one line for each file with all values and esds. Beside it comes `series-sequence.h5` with the same
in HDF5. In the window open "Series" at the bottom, "Choose files…", then "Refine all files".

![A series of four files in the window](guide/series.png)

Fit the first file well before you start the series, and look at a few fits in the middle and at the end.

### Peaks and an unknown cell

```sh
braggfit peaks examples/lab6.toml --save peaks.h5
braggfit index peaks.h5 --systems cubic,tetragonal,hexagonal --compare 1
```
```text
pattern: 31 peaks, 25 used
[...]
  1   71.0 2012.9  499.5  20/20      71.84  cubic        P 4.157135(98) 4.157135(98) 4.157135(98) 90 90 90  zero 0.0333  (trial, dichotomy)
[...]
   1     0.0   11.24           24  P m -3 m, P m -3, P 4 3 2, P -4 3 m, P 2 3
[...]
```

The columns before the volume are the rank and two figures of merit, then how many lines the cell explains.
`--compare` fits the whole pattern with the first cells and lists the space groups. Groups in one line cannot be told
apart by their absences.

**Check the peak list first.** One false peak can give a false cell. Here BraggFit leaves out six small bumps, because
the like of each stands beside other strong lines too; the list of `braggfit peaks` marks them "not used". A line of an
impurity is not told that way: take it out yourself, with `--unused` or in the window. The table of space groups is a
help and not a verdict either.

In the window: Tools ▸ "Peaks of the pattern" ▸ "Find the peaks", then Tools ▸ "Cell from the peaks" ▸ "Look for the
cell", "Compare the cells" and "Le Bail fit".

![Cell from the peaks in the window](guide/cell.png)

### Atom positions from the pattern

`examples/search.toml` is a simulated sulfate with a known cell, space group and composition. The search moves Pb and
a rigid SO4 group.

```sh
braggfit search examples/search.toml --save solved.h5
braggfit rietveld solved.h5 --stages examples/search-stages.toml --save solved-fit.h5
```
```text
[...]
== solution 1: 10 of 10 runs  cost 0.0015  spread 0.000 Å
[...]
Rp 3.133%  Rwp 4.562%  Rexp 4.567%  chi2 0.998  unexplained 0.0%  (2126 points, 21 free)
[...]
```

All ten runs found the same solution, and it refines down to the noise. If the runs disagree, do not trust the first.
The coordinates may differ from those in the comment of the file by another origin or the mirror image, which a powder
pattern does not tell apart. In the window: Tools ▸ "Search for a structure".

### Magnetic moments

`examples/moments.toml` is a simulated neutron pattern with two magnetic Mn atoms. The block `[phase.magnetic]` in it
names the propagation vector and the magnetic atoms.

```sh
braggfit representations examples/moments.toml --atom Mn1 --wave 0,0,0
braggfit search examples/moments.toml --save moments.h5
braggfit rietveld moments.h5 --save moments-fit.h5
```
```text
[...]
warning: the first 2 solutions explain the intensities equally well: these data do not tell them apart
[...]
Rp 1.753%  Rwp 2.821%  Rexp 2.925%  chi2 0.930  unexplained 0.0%  (1441 points, 5 free)
[...]
net moment of A: 1.6334 μB per cell (-0.7897, -1.089, -1.125 along a, b, c), 1.6334 μB per asymmetric unit, 67.9 kA/m
[...]
```

![The moments found, drawn in the cell](guide/moments.png)

Take the warning seriously: the second solution has the two atoms exchanged and fits as well.

The table of magnetic form factors is not part of BraggFit. The example brings a made-up one. For your own work
`scripts/fetch-magnetic-form-factors.sh` and the page [Magnetic structures](reference/magnetism.md#form-factors) tell how
to supply the table. Tools has "Propagation vector", "Magnetic structures" and "Structure in 3D", and an `.mcif` file is
read like a CIF.

## 7. Coming from FullProf or GSAS-II

The button "Notation: BraggFit" switches the names and units in the window to those of FullProf or GSAS-II. Files keep
the BraggFit ones.

| FullProf | BraggFit | note |
|---|---|---|
| `Zero` | `pattern/zero` | |
| `SyCos` | `pattern/displacement` | in mm; needs `radius_mm`. Read as `<phase>/shift_cos_theta` for a plate under a fixed beam or in transmission |
| `SySin` | transparency, or `pattern/offset_along` | by the geometry |
| `Scale` | `<phase>/scale` | another normalization, so the numbers differ |
| `Bov` | `<phase>/b_overall` | |
| `Biso` | `<phase>/<atom>/uiso` | B = 8π² U |
| `Occ` | `<phase>/<atom>/occ` | FullProf: occupancy × site multiplicity / general multiplicity. BraggFit: 1 is a full site |
| `U`, `V`, `W` | `pattern/U`, `V`, `W` | FullProf: FWHM² in deg². BraggFit: variance in deg², smaller by 8 ln 2 = 5.545 |
| `X`, `Y` | `pattern/Y`, `pattern/X` | **exchanged**: X goes with tan θ in FullProf and with 1/cos θ in BraggFit |
| `S_L`, `D_L` | `pattern/S_L`, `pattern/H_L` | |
| `Pref1` | `<phase>/march` | March-Dollase |
| `muR` | `pattern/muR` | |
| codewords | `[[stage]]`, `tie = "…"`, `min`, `max` | parameters with the same codeword number become tied |
| Le Bail (`Jbt` = 2) | `braggfit lebail` | |

| GSAS-II | BraggFit | note |
|---|---|---|
| `U`, `V`, `W` | the same names | GSAS-II: 0.0001 deg². BraggFit: deg² |
| `X`, `Y` | the same names | GSAS-II: 0.01 deg. BraggFit: deg |
| `SH/L` | `pattern/S_L` + `pattern/H_L` | BraggFit starts each from half of it |
| `Zero`, `Polariz.`, `Lam` | `pattern/zero`, `polarization`, `wavelength` | |

**A `.pcr` into BraggFit.** In the window "Import" ▸ "FullProf PCR…". On the command line `braggfit-pcr check` says
whether a file can be read, and `braggfit-pcr convert` writes a project folder. **A project as `.pcr`:** "Export" ▸ "PCR
file for FullProf…", or `braggfit pcr`:

```sh
mkdir -p try/pcr
braggfit pcr try/mixture.h5 --out try/pcr/mixture.pcr
braggfit-pcr check try/pcr/mixture.pcr
braggfit-pcr convert try/pcr/mixture.pcr --out try/back
braggfit rietveld try/back/project.toml
```
```text
[...]
try/pcr/mixture.pcr: line 18: Wdt: the peaks get longer tails than in the program, so refine the scale and the background again: it ends a peak at 60 times its width, and up to 0.27 % of the area of a peak lies beyond
[...]
weight fraction LaB6              40.448%  esd 0.112
weight fraction Si                59.552%  esd 0.112
[...]
```

Read the notes that a conversion prints: they name what was changed or left out. On the way out these are lost or
altered:

- data in bins: FullProf calculates heights, so W is written with the bin width in it
- more than two lines of the source: two are written
- restraints and rigid bodies: their atoms are written free
- a thin plate, a film, some corrections of roughness and extinction: there is no counterpart

If the curve of the `.pcr` would differ by more than 0.1 % of the highest point, BraggFit refuses and says so.
`--anyway` writes the file all the same. The capillary example shows it:

```sh exit=1
braggfit pcr try/capillary.h5 --out try/pcr/capillary.pcr
```
```text
error: a .pcr would not give the curve of this project:
bins of pattern: the program has the height at each point, not the mean over a bin; W holds the width of the bin, as a W refined in FullProf does
pattern: the curve of the file is 0.289 % of the highest point off at most, at 12.110; Rwp 2.195 % here, 2.195 % by the file
--anyway writes it all the same
```

On the way in, `braggfit-pcr convert` stops at something that a project cannot hold. `--drop-unsupported` leaves it out
with a note.

**A `.instprm`** is read by "From file…" in the form "New refinement" and by "Import" ▸ "Instrument (.instprm, .prm,
.irf)…" in an open project. Files for constant wavelength (type `PXC` or `PNC`) with one wavelength work; the units
are converted and the notes say how. BraggFit does not read GSAS-II project files (`.gpx`): export the CIF and the data
from there.

## 8. Working with an AI client

An AI program that speaks MCP, such as Claude Code, can work on the project you have open. You see each change on the
screen.

1. Tools ▸ "AI client". Tick "Read only" if it should look but not change anything.
2. Press "Let an AI client in". The panel then shows an address, a token and, under "For Claude Code, once:", a
   command to copy. Run that command in a terminal, and start the client.
3. Ask for something, such as "why is chi2 high?". A line below the menus says what the client does. "Stop" ends its
   job.
4. "What it did" lists its calls. "Undo AI changes" goes back to how you left the project.
5. "Switch off" ends the access.

**The token is a secret.** Whoever has it can change the project, and can read and write files in the folder that the
panel names. Do not put it into a chat, an e-mail or a repository. The server listens only on your own computer
(127.0.0.1). What the client reads may go to the company that runs the AI: think of that before you open unpublished
data.

Without a window, `braggfit mcp lab6.h5 --folder .` serves a project over stdio, and `--http 8123` over HTTP. HTTP takes
the token from the environment variable `BRAGGFIT_MCP_TOKEN` or prints a random one. With
`--export` the client writes only into that folder.

An AI makes mistakes in crystallography that sound right. Check the result as you would check that of a new student:
plot, distances, esds.

## 9. Files, troubleshooting and limits

### Files that BraggFit writes

| file | from | content |
|---|---|---|
| `.h5` | "Save as…", `--save` | the project with its data and history, and the results as plain HDF5 tables |
| `.json` | the same | the project with its data and history |
| `.cif` | `braggfit cif`, "Export" | the structure with esds |
| `.cif`, `.html`, `.tex` | `braggfit archive`, "Export" | the whole refinement for an archive, or a report |
| `.csv` and `-sequence.h5` | `braggfit sequence --table` | a series |

Reading the `.h5` in Python (needs `h5py` and `numpy`):

```python
import h5py
import numpy as np

with h5py.File("lab6.h5") as f:
    data = f["pattern/data"]
    two_theta = data["radial_axis"][:]
    observed = data["I"][:]
    calculated = data["calculated"][:]
    print(len(two_theta), "points, Rwp", f["pattern/agreement/Rwp"][()])

    fit = f["refinement/parameters"]
    names = [n.decode() for n in fit["name"][:]]
    i = names.index("LaB6/a")
    print(names[i], fit["value"][i], "+-", fit["value_errors"][i])

np.savetxt("lab6-curves.txt", np.c_[two_theta, observed, calculated])
```
```text
5332 points, Rwp 0.08699891096487664
LaB6/a 4.156945580923779 +- 2.592264445908806e-06
```

Here Rwp is a fraction, not a percentage. `pattern` is the name of the pattern. `background`, `difference`, `I_errors`
and `calculated_LaB6` lie beside the curves, the reflections are in `pattern/reflections_LaB6`, and the covariances in
`refinement/covariance`. BraggFit itself reads back only the project in the file, so changing the tables changes
nothing.

### Troubleshooting

| what you see | what to do |
|---|---|
| The window does not start | A system library or a graphics driver is missing: see section 1. The command line works without them. |
| `error: data needs its sampling, "point" or { bin_width = … }` | Say which: section 4. |
| `a bin width of … does not fit points … apart`, or a warning that it is below the step | Write the spacing of the data. |
| `No such file or directory` for the data | Paths start at the folder of the input file. For `--out` the folder must exist. |
| "Converged" with a high Rwp | Look whether the lines overlap; read "Problems" and "Worst regions". |
| `nothing is free to refine: free some parameters first, …` | Tick a step on the left. |
| The cell is too long or too short by many esds | Wavelength, zero against displacement, and the geometry of the plate. |
| uiso ends at 0 | Absorption, polarization, geometry: section 5. |
| The window ended by a fault | Start it again: it offers what was not saved. After a kill or a power cut it cannot, so save. |

### Known limits

- Only merged powder patterns of 2θ, time of flight or energy, and lists of intensities. No detector images.
- Real beamline data of PAL 4B and 9B have not been validated. Check against a standard.
- The axial profile covers the diffracted beam only. Without Soller slits in the incident beam the cell comes out a
  little long: about 0.00017 Å on SRM 660c.
- esds take neighbouring points as independent and are not scaled by chi2.
- Many weak reflections in a Le Bail fit bias the cell and the widths by up to 0.5 esd, because intensities cannot be
  negative. The program warns.
- Bins wider than three times the narrowest peak are refused.
- In published test cases a few values lie outside the expected range. The page
  [Validation and known limits](reference/validation.md#results-outside-their-allowed-range) names them, with numbers.

If you find a fault, keep the project file. It holds the data and the history, so somebody else can see what you saw.
