# Files of FullProf, SHELX, PowderCell and GSAS

What is taken over from input files of other programs, and how a project becomes a PCR file.

- [Structures from other programs](#structures-from-other-programs)
- [Instrument files](#instrument-files)
- [PCR files into a project](#pcr-files-into-a-project)
- [A project as a PCR file](#a-project-as-a-pcr-file)
- [Structure search of GLOpSAnn](#structure-search-of-glopsann)
- [Pawley refinement](#pawley-refinement)
- [Pair distribution function of MolPDF](#pair-distribution-function-of-molpdf)

Files that `braggfit` writes for other programs are under [reflections](results.md#reflections-for-other-programs),
[maps](results.md#files-of-a-map) and [structure files](structure-files.md).

## Structures from other programs

Wherever a CIF starts a phase, the files below do too.

### SHELX (`.ins`, `.res`)

| In the file | Becomes |
|---|---|
| cell, `LATT`/`SYMM`, elements, atoms | the phase |
| `DFIX`, `DANG`, `SADI`, `SAME`, `SUMP`, `SIMU`, `ISOR`, `DELU`, `RIGU` | restraints; `DELU` keeps the directions of the bonds as they are in the file |
| `EXYZ`, `EADP`, free variables, riding hydrogen atoms, U as a multiple of another atom's | ties |
| the groups of `AFIX` 6 and 9 | rigid bodies about their first atom (`phase/C1_group/x`, `theta`, ...); a `[[body]]` with one of the atoms takes the place of such a group |

A note names every other instruction. An entry for all of `phase/*/x` leaves the ties of the file as they are, one with the name of
a parameter replaces its tie.

### Crystal files around FullProf (`.cfl`)

A crystal file of the programs around FullProf (`Bond_Str`, `GLOpSAnn`) gives cell, space group and atoms, `DFIX` and `AFIX` as
restraints, and a molecule (`MOLEX`) as a rigid body whose Z-matrix can be refined.

- Occupancies are m/M times the occupancy there and are turned back.
- The images a restraint names by the number of an operation are found by its distance, as the order of the operations differs
  between versions of those programs; a note says when the coordinates of the file do not settle one.
- `BVPARM` and `BVEL` come back as the options of `braggfit valences` and `braggfit valence-map` that ask for the same.

One that says more becomes a whole project: see [GLOpSAnn](#structure-search-of-glopsann), [Pawley](#pawley-refinement) and
[MolPDF](#pair-distribution-function-of-molpdf).

### PowderCell (`.cel`)

Cell, space group and atoms, each with its atomic number or its ion, occupancy and B. Only the first setting of a group is read, as
PowderCell counts the others in its own way; where a group has two origins, the first is taken and named.

## Instrument files

"From file…" in the window's form for a new refinement reads the instrument parameters of

- GSAS-II (`.instprm`),
- GSAS (`.prm`, `.ins`, `.inst`, `.iparm`: profile functions 1 to 5 for one wavelength and for times of flight),
- FullProf, its resolution file (`.irf`),

and says what it converted and what it left out. "Import" (`import_model`) puts such a file onto a pattern of the open project. A file
for times of flight goes onto a pattern of a bank only: it sets the angle, difC, difA and zero, the pulse and the widths.

## PCR files into a project

**Window:** the menu "Import". **AI client:** `import_model`.

**Moments.** A PCR file with moments needs the [table of magnetic form factors](magnetism.md#form-factors): "Choose table…" in the window's form for
a PCR file, `magnetic_form_factors` in `import_model`.

**What the file leaves open.** The form also asks how the sample was held and for its temperature where the file leaves that open:
`geometry` and `temperature` in `import_model`.

**Search for a structure or for moments.** A PCR file that looks for them in the list of one phase (`Cry` 2 or 3) becomes a project
for `braggfit search` too: what has a codeword moves within the limits of the file, the rest stays, with the cooling, cycles and seed of
an annealing. Random trials become an annealing within the same limits. With `Ipr` −1 or −2 the points of the profile come along
from the `.spr` file beside it. `braggfit rietveld` refines the same file from its values.

**The list of a crystal.** A PCR file that calculates it (`Cry` 4) becomes a project without data. A note has the command of
`braggfit simulate-crystal` with the range of angles and, for flipping ratios, the orientation and the beam.

**Atoms under some of the operators only** (`In`, `Fin`) get the group of the operators they all share; the images that it does not
give become atoms of their own (`O_2`, ...), whose coordinates, occupancy and displacements are tied to the first. FullProf
multiplies one reflection by the number of its images under the whole group; here all of them are calculated, so the intensities
differ from it where the atoms do not have its symmetry.

## A project as a PCR file

`braggfit pcr pbso4.toml --out pbso4.pcr` writes a project as a PCR file for FullProf, with the present values, what is refined, ties and
limits as codewords, and the names of our parameters as comments. Beside it come the measured points and, where a phase needs one,
its list of reflections. A file that is there already with other contents, as after a refinement, is not written over.

**Window:** "PCR file for FullProf…" in the menu "Export" tells what the file lacks before it asks for a name. **AI client:** the tool
`export` with the kind `pcr`.

### What is written

- Powder patterns of one wavelength (or two lines), X-rays and neutrons, and those of times of flight, with any number of phases and
  patterns, Rietveld or Le Bail.
- Patterns over energies whose phases are all Le Bail phases (FullProf has no intensities of a structure there).
- Lists of integrated intensities of crystals and powders with their domains, also in a white beam, and flipping ratios of a crystal.
- Modulated phases with their generators, waves and crenels, for one to three incommensurate wave vectors, all their satellites or a
  chosen set: a crenel only beside a single wave vector; at most four harmonics on an atom with waves of its nucleus, six on one with
  moments alone.
- Turbostratic layers of nuclei with `LAYER_A`, `LAYER_B` or `LAYER_C`.
- Moments with matrices or basis functions under the operators they obey, and otherwise atom by atom. A phase with nuclei and moments
  becomes two phases of one cell and scale, in a list one phase of both.

What only changes a refinement, as restraints or the atoms of a rigid body, which are written free, is named and written.

### Differences of the curve

The form factors, f′ and f″ and the scattering lengths are ours, so the curve is ours too.

- **Form factors.** FullProf joins the points of a table of form factors by straight lines; where these miss our curve by more than
  0.1 % it is said.
- **Flipping ratios.** FullProf takes the ⟨j⟩ integrals from a table of its own; ours are written to `pbso4_form_factors.txt`, which the
  converter takes with `--magnetic-form-factors`.
- **Orbitals and multipoles.** FullProf turns a density by the operators of the group in the axes of the density itself, so they are
  written along the axes of the crystal.
- **Bins.** FullProf has the height of a peak at each point and not the mean over a bin, so W (Sig-1 over times) of the file holds the
  width of the bins as well, as a W refined in FullProf does. For peaks of Gaussian and Voigt form this holds to 0.1 % up to bins of
  about a quarter of the FWHM; other shapes with long tails lose more.
- **More than two lines** of the radiation: two are written, with the mean wavelengths, the ratio and the mean width of those they
  stand for; the message names them.

What the file cannot say is printed. Where the curve could differ by it, the file is read back, and the largest difference of the two
curves is told in % of the highest point, with Rwp of both. Up to 0.1 % the file is written with that note, above it only with
`--anyway`: a thin or transparent plate, a film, roughness by Suortti, extinction at one wavelength or of nuclei and moments together,
displacement modes, sizes and strains without a counterpart there.

## Structure search of GLOpSAnn

A `.cfl` file that also says how `GLOpSAnn` is to look for its structure (`HKL-OBS`, `OPTIMIZE`, `VARY`, ...) becomes a project for
`braggfit search` by `braggfit-pcr convert one.cfl --out FOLDER`, by the import of a PCR file in the window or by `import_model`.

- **Taken over:** list, points of a profile (`PROFILE-OBS`), what moves within which limits, ties, `DFIX`, `AFIX`, `Damin`,
  `Coordination` and bond valences as contacts with the weights of `OPTIMIZE` among them, the number of runs and cycles.
- **Bond valences** need your own table as `bvparm.cif` beside the file. The Coulomb part of `bvs_coulomb` becomes the contact
  `repulsion` between ions of like charge.
- **A torsion** is taken over at 0° and 180° only, as the sign of others is not settled.

Notes name what was left out.

## Pawley refinement

A `.cfl` file with the patterns and phases of a Pawley refinement (`PATTERN_`, `PHASE_`, `PAWLEY`, `COMMANDS`) becomes a project for
`braggfit lebail` in the same ways, with the data file that it names beside it.

**Taken over**

- angles and times of flight, several patterns and phases;
- profiles, the split one and that of Thompson, Cox and Hastings by angle also folded with that of the instrument (`IRF_`);
- backgrounds of Chebyshev terms, a refined polynomial or points, with broad peaks; `BCK_MIN` and `BCK_POSITIVE` become `least` of the
  background;
- isotropic size and strain with their Gaussian and Lorentzian parts;
- sizes that depend on the direction: quadratic, platelet, needle, by rules with the sets of planes, axes and satellites, harmonics;
- strains that depend on the direction: quartic, along an axis, harmonics, another law in each pattern where the file says so;
- satellites of up to three wave vectors with the operators of a superspace group, of one also with its symbol (`Pnma(0,0,g)0s0`);
- magnetic space groups (`SHUB` with a symbol of Belov, Neronova and Smirnova or their number, a unified symbol or one of Opechowski
  and Guccione, or operators) and which of their reflections there are (magnetic and nuclear satellites too, where an operation
  reverses time and shifts the waves alone);
- single reflections, `Pawley_Region`, `Fixed_Intensities`, the restraint of overlapping reflections, and `VARY`, `FIX`, `TIE`,
  `CONSTRAIN` and `LIMITS`.

**Different here**

- Components of wave vectors that the superspace group ties to each other move together, where the program moves each by itself.
- Of the harmonics of a size those of triclinic, monoclinic (unique axis b) and orthorhombic crystals are converted, turned at the
  starting cell, and the first three of cubic ones; elsewhere only the constant.
- Those of a strain are converted except for classes where the program does not widen by them (hexagonal, cubic) or by ones without
  the symmetry of the crystal; it refines them all by one amount, `braggfit lebail` each by itself.
- A shape of the instrument over times of flight is not converted; what is only left out needs `--drop-unsupported`.

## Pair distribution function of MolPDF

A `.cfl` file of `MolPDF` with a measured G(r) (`PDFGETFILE`) becomes a project for `braggfit rietveld` in the same ways.

- **Taken over:** several patterns of X-rays and neutrons, phases with their fractions, `DELTAS`, `SPHSIZE`, `SHARPF` with its model,
  `VARY`, `FIX`, `EQUAL`, `GVARY`, `GFIX`, and the distances and angles of `RESTR_FILE`.
- **Another G(r).** That program calculates G(r) a little differently, and notes say where, so values refined there are a start and not
  the end.
- **A supercell** is left out: the program makes the cell larger without filling it with atoms.
- **Torsions.** `TFIX` is taken over at 0° and 180°, as the sign of other torsions is not settled; a restraint of a `torsion` holds
  those.
