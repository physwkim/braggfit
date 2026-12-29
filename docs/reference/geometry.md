# Distances, polyhedra, bond valences

What a structure says of its bonds, with or without a fit.

- [From a project or a CIF](#from-a-project-or-a-cif)
- [Distances and angles](#distances-and-angles)
- [Restraints from the present values](#restraints-from-the-present-values)
- [Coordination polyhedra](#coordination-polyhedra)
- [Bond valences](#bond-valences)
- [Charges of the ions](#charges-of-the-ions)
- [Bond valence maps](#bond-valence-maps)
- [Many structures side by side](#many-structures-side-by-side)

## From a project or a CIF

A CIF does in place of a project or an input, `braggfit geometry pbso4.cif`, as it does for `restraints`, `polyhedra`, `valences`,
`charges`, `valence-map`, `draw` and `groups`. Without a fit the esds come from those of the cell and the positions in the CIF,
taken as independent since a CIF has no correlations; a phase whose cell, positions or occupancies are no longer those of its CIF
has none.

**Window:** "Open…" takes a CIF. **AI client:** over MCP `open_project` does. The instrument is then a stand-in, neutrons of 1 Å,
until you set another.

## Distances and angles

`braggfit geometry lab6.h5 --reach 2.5` lists distances and angles, with esds after a fit.

## Restraints from the present values

`braggfit restraints lab6.h5 --reach 2.1 --distances 0.02 --angles 2` writes the same as `[[restraint]]` entries, each to its
present value with these σ (0 leaves a kind out): one for all that symmetry makes the same, none for those that no position
changes. Put the values you know from elsewhere in their place. What the entries mean is under
[restraints](parameters.md#restraints).

**Window:** "Restrain to the present values" adds them to the model. **AI client:** over MCP `geometry` gives them with
`sigma_distances` and `sigma_angles`.

## Coordination polyhedra

`braggfit polyhedra pbso4.h5 --centre S --corners O --reach 2.2` gives the coordination polyhedron of each such atom:

- the volume of the convex hull and the mean distance with their esds,
- the effective distance (N/Σd⁻³)^⅓ and the distortion ⟨((d − d̄)/d̄)²⟩,
- how far the atom is from the middle of its corners,
- for tetrahedra and octahedra the quadratic elongation and the variance of the angles.

Then come the shortest, mean and longest distance of each pair of elements, and with `--step 0.05` how many distances of the cell
lie in each interval of that many Å.

**SHAPE.** `--shape sulfur.dat` writes the polyhedra as input of the program SHAPE 2.1 too, by its manual, to be compared there
with up to 12 ideal ones; all must have the same number of corners. The file was not opened in SHAPE.

**Window:** below the distances, and "Export for SHAPE…". **AI client:** over MCP it is `polyhedra`, and `export` of `shape`.

## Bond valences

`braggfit valences pbso4.h5 --charges Pb=2,S=6,O=-2 --table bvparm.cif` gives

- the bond valence sum of every atom, s = exp((r0 − d)/b) over the bonds to `--reach` (4.5 Å), with the esd of the distances,
- the global instability index in four forms: the root mean square of sum − charge over the atoms of the cell (the usual one)
  and over those of the list, and the mean of |sum − charge| and of its share of the charge.

`--charges` is for atoms whose charge the CIF does not give. `--pair "Pb2+ O2- 2.112 0.37"` gives r0 and b by hand and goes before
the table.

**The table.** No table comes with the program: the one of the IUCr (`bvparm*.cif`) may be passed on for non-profit purposes only,
so name your own copy of it.

**Softness in place of a table.** The table may also be a text of your own with a line for each ion, its softness (1/eV), its
radius (Å) and for a cation the usual number of bonds, as in `Li+ 0.1 0.59 4` and `O2- 0.2 1.4`, and lines such as
`Na+ O2- 1.7 0.4` for pairs that are known, which go first. For the other pairs b follows from the difference of the softnesses by
the polynomials of softBV (Chen and Adams, 2017) and r0 from the sum of the radii, a bond of that length having its share of the
charge. The polynomials were fitted to cations of the main groups, and a pair whose softnesses differ by less than −0.05 or more
than 0.3 gets no parameters.

**Window:** "Distances, angles and bond valences" of the model. **AI client:** over MCP it is `bond_valences`.

## Charges of the ions

`braggfit charges pbso4.h5` finds what `--charges` needs: of the common charges of the elements those that make the cell neutral, where
the sign of S, N, P, C, H and the like follows from the atoms bonded to them, so that S has 6+ in a sulphate, 2− in a sulphide and
1− in the pairs of pyrite.

- The likeliest come first, and with `--pair` or `--table` the one with the least instability index.
- `--charges Fe=3` fixes what you know, and the charges of the CIF are kept.
- Every atom gets one whole charge, so mixed valence on one site is not found; where nothing is neutral, as with atoms left out of
  the CIF, the line says what remains.
- The last line guesses which ion may move, by its element alone.

**Window:** "Find the charges", where "Take" fills in the charges and the ion of the map. **AI client:** over MCP it is `charges`.

## Bond valence maps

`braggfit valence-map li2o.h5 --ion Li+ --charges Li=1,O=-2 --pair "Li+ O2- 1.17 0.52"` takes the atoms of that ion out and gives
|sum − charge| for one ion at every place of the cell: the share of the cell near the minimum, and how far above the minimum a way
without end first opens along a, b and c and in one, two and three directions (percolation).

**As an energy.** With `--well "O2- 2.07"`, the distance of the lowest energy, it is an energy in eV instead, with a list of its
minima: Morse potentials of the bonds and a repulsion of like charges, for which it needs `--radii` and `--screening` (Adams and
Rao, 2011). `--energy` takes distances and radii that you do not give from the ions of such a table.

**Files.** `--out map.ccp4` writes the map, `--out map.grd` the same for VESTA, `--out map.txt` the list.

**Limits.** The crystal is rigid in it, so the heights serve to compare structures and are no measured activation energies. No
parameters come with the program.

**Window:** below the sums. **AI client:** over MCP it is `valence_map`.

## Many structures side by side

`braggfit survey PbSO4.cif Li2O.cif --table bvparm.cif` puts many structures side by side, each as its CIF has it and without a
project: the charges as `charges` finds them, what they leave in the cell, the instability index in three forms, and with `--map`
the same map for each, of the ion that may move or of the one that `--ion Li+` names, with the share and the volume of the cell that
is open to it and how far it has to rise along a, b and c and in all directions.

- A summary follows with the least index and the lowest ways.
- A file that cannot be used, a pair without parameters or a charge that remains is said by name and does not stop the rest.
- `--out survey.csv` writes a table for a spreadsheet.
- The options for charges, pairs and energies are those above and hold for every file.

**Window:** "Many structures" below the map. **AI client:** over MCP it is `survey_structures`, a job.
