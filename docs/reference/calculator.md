# Calculator

`braggfit calculator` has small calculations without a project. An AI client has `calculator`, and the window has Tools >
Calculator; both also take the phases of the project for `factors` and `positions`.

| name | gives |
|---|---|
| `planes` | d, Q, 2θ, multiplicity and absence of reflections |
| `convert` | one of d, 2θ, Q and sin θ/λ to the others, also to another wavelength |
| `angles` | angles of planes and directions, `"(1 1 1)" "[0 0 1]"` |
| `transform` | cell, indices and coordinates with other axes |
| `points` | distance, angle, torsion, and with `--group` the shortest distance between equivalents |
| `matter` | [density, F(000), absorption, μR and the neutron scattering length density of a formula](#matter-and-factors) |
| `factors` | [F of a CIF](#matter-and-factors) |
| `positions` | [coordinates in Å, centroid, a place along a line](#positions) |
| `displacements` | [U, B, β and the ellipsoid](#displacements) |
| `matrices` | [products, determinant, inverse](#matrices) |
| `orientation` | [cell and axes from a UB matrix](#orientation) |
| `star` | [star of a propagation vector](#star) |
| `ions` | [electron configuration and moments](#ions) |
| `radii` | [radii from your own table](#radii) |
| `faces` | [volume and surface of a crystal](#faces) |
| `file` | [what a file of another program says of a crystal](#files-of-other-programs) |
| `symmetry` | [operations, Wyckoff positions, subgroups](#symmetry) |
| `molecule` | [Z-matrix and torsions of a molecule](#molecule) |

## Matter and factors

`braggfit calculator matter CeO2 --units 4 --cell "5.411 5.411 5.411 90 90 90" --wavelength 1.5406` is an example. The X-ray
absorption is the photoelectric part, from f″: scattering, which adds more the lighter the element and the shorter the
wavelength, is not in it. The built-in tables have no neutron absorption; `--neutron-absorption` takes it.

An atom without a displacement in the CIF gets U = 0.005 Å² in `factors`, as in a phase, and a warning names it.

## Positions

`braggfit calculator positions --cif sulfate.cif --along 0.9 O1 O2` gives the fractional coordinates of the atoms and those in Å
in axes at right angles, their centroid, and with `--along` the place at that many Å from the first towards the second: the
hydrogen of a donor O1 and its acceptor O2.

- In place of a label stands `"x y z"`, and `--cell` in place of the CIF; without either all atoms of the CIF are listed.
- X is along a and Z along c*, as for rigid bodies, or with `--frame c` X along a* and Z along c. `--cartesian` reads the
  numbers in Å in these axes.
- An atom stands where the CIF lists it: give the coordinates of an acceptor that is an image by symmetry.

## Displacements

`braggfit calculator displacements --cell "5 6 7 90 100 90" "0.01 0.012 0.02 0 0.003 0"` gives U, B and β from any one of them,
by `--kind`, the equivalent U and B, and the axes of the ellipsoid with the r.m.s. displacement along each. Six values are
11 22 33 12 13 23, or with `--shelx` 11 22 33 23 13 12; a single number is isotropic and needs no cell.

## Matrices

`braggfit calculator matrices "P I" "b a -c"` multiplies matrices, the first on the left, and prints the determinant, the
inverse and the eigenvectors of the product. A matrix is written row by row, `1 0 0; 0 1/2 1/2; 0 -1/2 1/2`, or by a name,
here and in every option that takes one: `I` and `-I`, new axes as `a+b -b 1/2c`, or two lattices of
`P A B C I F R_obv R_rev`, which take the axes of the first to a cell of the second.

## Orientation

`braggfit calculator orientation "0 -0.2 0; 0.2 0 0; 0 0 0.1"` gives the cell, its volume and the axes a, b and c along those of
the diffractometer from a UB matrix, whose columns are a*, b* and c* (its rows with `--transposed`). `--multiplied-by` takes
the wavelength, or 2π, where the matrix holds it.

## Star

`braggfit calculator star "P m -3 m" "0 0 1/2"` lists the arms of the star of a propagation vector with an operation that leads
to each, whether −k is among them, and the operations of its little group. With `--cell` and `--wavelength` it adds d, Q and
2θ of the satellite of 0 0 0.

## Ions

`braggfit calculator ions Fe3+ Dy3+` prints the electron configuration of atoms and ions, the ground state by Hund's rules with
S, L, J and g, the ordered and effective moments of J and of the spin alone, and the spin of d⁴ to d⁷ in a strong octahedral
field. With more than one open shell it gives the configuration only.

## Radii

`braggfit calculator radii radii.txt "Fe3+ 6 HS" O2-` looks up radii of ions in a table of your own, and adds those of two ions.
The table has a line for each radius, as `Fe3+ VI HS 0.65 0.79`: the ion, its coordination in either kind of numbers, a spin
state where there is one, the radius in Å, and a second one, as the crystal radius, if you have it. No table comes with
BraggFit.

## Faces

`braggfit calculator faces --cell "5 5 8 90 90 90" --group "P 4/m m m" "1 0 0 0.05" "0 0 1 0.02"` takes faces of a crystal with
their distances in mm from a point inside, and prints the area of each, the volume, the surface, the longest and the least
width, and the radius of the sphere with the same volume. With `--group` a face stands for its whole form. `--file` reads the
faces from a text, one in a line, or from a CIF that lists them, which gives the cell too.

## Files of other programs

`braggfit calculator file crystal.p4p` prints what a file of another program says of a crystal:

| file | program | read |
|---|---|---|
| `.p4p` | SAINT | the cell with its σ, the wavelength and the orientation |
| `.m50` | Jana | the cell, wavelength, space group with its operations, formula, units in the cell and wave vectors |
| `.x` | DENZO | the cell, wavelength, space group and orientation, for one image |

It says so where the cell of the orientation matrix is another than the one given, and where the operations are not those of
the group with its usual axes and origin. Records of further domains and faces in a `.p4p`, twin and composite matrices in an
`.m50` are not read.

## Symmetry

`braggfit calculator symmetry "P n m a"` prints the operations of a space group with their elements, and its Wyckoff positions.
The group may also be a number, a Hall symbol or operations from which the others come (`"-x,y+1/2,-z; -x,-y,-z"`).

| option | meaning |
|---|---|
| `--axes "a,-c,b;1/2,0,0"` | takes it to other axes and another origin |
| `--point "0.02 1/4 0.99"` | adds the site: its letter and symmetry, what it leaves free of the position and of the β, and its orbit |
| `--subgroups 4` | lists the maximal subgroups up to that index, those that keep the translations and those that keep the rotations, with the axes and origin of each |
| `--subgroup 3` | then takes the third apart into its cosets, one for each domain, and says into which sites the orbit of the point falls |

The subgroups are computed, not looked up, up to the index 27: those that are equivalent only under a larger group are listed
apart. There are no supergroups, normalizers, Wyckoff sets or magnetic groups in it. The symbol of a site symmetry is that of
the setting of the tables that the output names.

## Molecule

`braggfit calculator molecule molecule.sdf` prints the Z-matrix of a molecule of an .xyz, .mol, .sdf, .pdb or .cif file, and the
torsions about bonds that are in no ring and not known to be double, with the number of atoms that each turns: these are what
a search has to vary. The atoms on one side of such a bond follow one torsion, the others are held to it, so that a change of
it turns the whole group.

- **Which molecule.** Where a file has several they are listed, and `--which` takes one by number, name or formula.
- **Molecules of a CIF** are completed by its symmetry; `--atoms S1,O1,O2,O3,O4` takes only these, as the sulfate of a salt.
- **Bonds** are those of the .mol or .sdf file, otherwise all distances up to 0.45 Å (`--reach`) above the sum of the
  covalent radii. Atoms whose bonds go on without end through a crystal are no molecule and are left out.
- `--first` sets the first atom, `--without-hydrogens` leaves the hydrogen out.

**A library of fragments** is a file of yours with several molecules, or a .txt, .res or .ins file with the `FRAG` … `FEND`
blocks of SHELXL, each between `<name>` and `</name>` as DSR writes them; none is supplied, and `.fpdb` is not read, as its
layout is not public.

**As a rigid body.**
`braggfit calculator molecule molecule.sdf --body own --cell "6 7 8 90 105 90" --group "P 21/c" --cif own.cif` also prints the
molecule as a `[[body]]` of an input and writes the CIF of a crystal that holds it, with its first atom at a general place;
for a molecule of a CIF, `--body` without `--cell` gives the body where it stands in that structure.
