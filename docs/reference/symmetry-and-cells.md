# Symmetry and cells

Other cells and axes for a phase, lower symmetry, and the space, magnetic and superspace groups.

- [Usual cells of a lattice](#usual-cells-of-a-lattice)
- [Take a phase to other axes](#take-a-phase-to-other-axes)
- [Write a phase in a subgroup](#write-a-phase-in-a-subgroup)
- [Displace atoms at random](#displace-atoms-at-random)
- [Move a cell by hand](#move-a-cell-by-hand)
- [Find space groups and magnetic groups](#find-space-groups-and-magnetic-groups)
- [Space groups from the intensities](#space-groups-from-the-intensities)
- [Place a magnetic group in a phase](#place-a-magnetic-group-in-a-phase)
- [Magnetic subgroups](#magnetic-subgroups)
- [Superspace groups](#superspace-groups)
- [What a superspace group allows at a site](#what-a-superspace-group-allows-at-a-site)

## Usual cells of a lattice

`braggfit cell "a b c α β γ"` takes any cell of a lattice, with its centring (`--lattice`), and lists:

1. the reduced cell of Niggli,
2. the usual cell of each symmetry that the lattice has, the highest first,
3. for each two-fold axis one that is P or C, and after a C one the I-centred one of the same axis.

Rhombohedral cells are on hexagonal axes. `off` is the largest angle by which an axis misses its direction, and `--within`
(1°) how much is let pass: 0 is exact, more may be chance or a small distortion, which the splitting of peaks decides. The
new axes stand in the old ones by rows. The lattice may have more symmetry than the crystal.

An AI client has `conventional_cell`, for a phase of the project as well, and so has the window: Tools, Conventional cell.
From there a Le Bail fit adds a phase in the new cell, without atoms, and Move the phase takes one of the project to the
new axes as it is.

## Take a phase to other axes

`braggfit axes project.json phase "1 0 1; 0 1 0; -1 0 0" --save new.json` takes new axes in the old ones by rows, any vectors
of the lattice that are right-handed, and `--origin "0 0 0.25"` in the old axes. Over MCP this is `change_axes`.

- **What goes along** in every pattern: atoms, displacements, moments with their waves, symmetry, special positions, ties,
  limits, restraints, texture, rigid bodies, and strain, size and shifts by direction. Layers with faults and layers
  without order go along while the axis of their stacking stays.
- **Check.** The calculated pattern is compared: if it moves by more than a millionth of its highest point, nothing is
  changed. A phase by Le Bail has no such check.
- **What does not.** No symmetry is added. Limits that have no meaning on the new axes are dropped with a note. Modulated
  phases and a strain whose law of h, k, l is another one there are refused by name.

**Standard setting.** The word `standard` in place of the axes takes the phase to the standard setting of its space group
in the tables, with the origin there: `braggfit axes new.json phase standard --save usual.json`, in the window the button in
Tools, Conventional cell. A monoclinic cell gets the shortest axes that leave the symbol as it is.

## Write a phase in a subgroup

`braggfit lower project.json phase "-x,-y,-z; -x+1/2,-y,z+1/2" --save new.json` writes a phase in the subgroup that these
operations make, for a structure that turned out to have less symmetry. The crystal and its calculated pattern stay the
same.

- `Fe` becomes `Fe_1`, `Fe_2` and so on where the subgroup no longer relates the atoms, each with its displacements and its
  moment.
- What came of a refined number is refined, what came of a tied one is tied, and what the symmetry held before is fixed
  and named in a note. Occupancies and isotropic displacements of the parts are tied to the first one.
- A small step away from there helps the fit, as at the place of the higher symmetry the pattern may not say which way an
  atom goes.
- A restraint of a distance holds the one that it names, no longer all that were equal to it.
- In a phase with moments the operations are those of its magnetic group; without any, the phase takes the symmetry of its
  moments as a whole.
- An atom whose rounded coordinates, as 0.33333 for 1/3, lie beside its special position is put exactly there first, which
  a note tells with both coordinates; so does `braggfit stack-layers`.
- A subgroup keeps the cell: for one that loses translations go to the larger cell with `braggfit axes` first.

Refused by name are modulated phases, layers with faults, rigid bodies, moments with another wave vector than 0, and
anything whose pattern would change, such as a texture or a strain by direction with terms that the subgroup writes
otherwise.

Over MCP this is `lower_symmetry`, and in the window the button Write in it below the subgroups of the phase.

## Displace atoms at random

`braggfit random-displacements model.toml phase --box 0.2 --supercell 4,4,4 --seed 1 --save disorder.json` makes a model of
disorder: the phase becomes a supercell without symmetry, and each atom goes anywhere in a cube with an edge of 0.2 Å
round its place. The mean square displacement along any direction is a twelfth of the square of the edge, on top of the
displacement parameters.

`braggfit simulate` then writes the pattern, with the weaker reflections and with the diffuse scattering between them, on a
grid that is finer the larger the supercell is.

Phases that `braggfit lower` refuses are refused, and more than 20000 atoms. Over MCP this is `random_displacements`, and in
the window the button Displace at random of Tools, Conventional cell.

## Move a cell by hand

In the window, Tools, Trial cell moves a cell by hand: a phase's own or one with a space group that you type. There is a
slider for each constant that the space group leaves free, and the last row under the curves shows where the reflections
go. With a list of peaks it counts those that have a reflection within half their width and names the others.

The project stays as it is until the phase takes the cell, or a typed cell becomes a phase for a Le Bail fit. Satellites
and magnetic reflections of the trial cell are not shown. An AI client has `trial_cell`.

## Find space groups and magnetic groups

`braggfit groups` lists the space groups, or with `--magnetic` the 1651 magnetic ones, by a part of the symbol (`"n'ma'"`), a
number, the crystal system, the lattice or the type.

`braggfit magnetic-group "Pn'ma'" --point "0.5 0 0"` prints the operations of one, the net moment that it allows, and the site
and moment at a point; `--axes` and `--origin` bring it from the setting of the BNS tables to that of a phase. P21' may be
P2 with 1' or P2_1', and is refused for the number instead. A group of types I to III has the same symbol after Opechowski
and Guccione as in the BNS tables; for type IV the number stands alone.

An AI client has `find_groups` and `magnetic_group`, and the window Tools, Space groups. There the operations of a magnetic
group go to a phase whose moments are given by atom; a translation with time reversal that the nuclear cell does not have
is given by a wave vector instead.

**Name operations.** The same command, tool and window find the group that operations make, its BNS and OG numbers, its
magnetic point group, and the axes and the origin of the tables in their own:
`braggfit magnetic-group "-x+1/2,-y,z+1/2,-1; -x,y+1/2,-z,1; -x,-y,-z,-1"`.

**Magnetic Hall symbols** after González-Platas, Katcho and Rodríguez-Carvajal (J. Appl. Cryst. 54, 338, 2021) do as well,
with a change of axes and origin after a colon: `braggfit magnetic-group "-P 4n' 1'u : -a/4-b/4,a/4-b/4,c;-1/8,-1/8,0"`. One
that could also be a BNS symbol needs the word before it, as `Hall P 4 2`.

## Space groups from the intensities

`braggfit absences fit.h5 --to 40` tells which space groups go with the intensities of a Le Bail or Pawley fit: those that
forbid no reflection that is seen, the ones with the fewest reflections first, then those with a single place against
them, which is named.

- Fit with a group without glide planes and screw axes first.
- Reflections nearer than `--apart` widths count as one.
- What is seen is above `--seen` percent of the strongest and above `--sigmas`, 3 if left out.
- It takes an .hkl file of FullProf from profile matching too, with `--system`.

An AI client has `groups_from_reflections`, and the window Tools, Space groups, From reflections.

## Place a magnetic group in a phase

`braggfit magnetic-group "P_c4/mcc" --in project.h5 --phase name --wave 0,0,0.5` finds where the group can lie in the axes of
a phase: for each place that is not a domain of another one the axes and the origin, the operations for the phase, and the
moment that each atom may have. The wave vector is that of the phase if left out, and has to be 0 or half a vector of the
reciprocal lattice.

An AI client has `place_magnetic_group`, and the window the button Places in, with Use place for a phase whose moments are
given by atom: its moments keep their sizes and turn to where the group lets them be.

## Magnetic subgroups

`braggfit magnetic-subgroups --in project.h5 --phase name --no-grey` lists the magnetic groups that moments with wave vector 0
can have in a phase: the subgroups of its space group with time reversal, one of each class of conjugates, with index,
type, BNS number, the axes and origin of the tables, and operations that make it.

`braggfit magnetic-subgroups "Pnma1'" --all` does so from a group by name, by its operations or by a Hall symbol. Operations of
superspace, `"-x1,-x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1"`, are taken too; a subgroup is named by the group of its average
crystal.

- They keep the cell, so a wave vector of 1/2 needs the cell after which the moments repeat: `--axes "2 0 0; 0 1 0; 0 0 1"`.
- The index is 2 unless `--index` or `--all` say otherwise, and `--kind 4` leaves one type.
- `--pick 3 --point "0.5 0 0"` takes one from the list, prints an operation for each of its domains with its kind (time
  reversal, antiphase, inversion, orientation) and the sites into which that one falls, each with its moment.

An AI client has `magnetic_subgroups`, and the window Tools, Space groups, Subgroups, where one becomes the magnetic
symmetry of a phase.

## Superspace groups

`braggfit superspace-groups "P n m a"` lists the superspace groups that a group of the average crystal makes with a wave: with
every kind of wave vector that it allows, one group of each class that a choice of axes, origin or wave vector joins, and
operations that make it, as `modulated-site` and a modulated phase take them.

- `braggfit superspace-groups 62.442 --pick 4` does so for a magnetic group and prints the operations of the fourth, with its
  centring translations.
- `--grey` adds time reversal by itself to a space group.
- `--waves "0 0 0.31"` leaves the groups with these wave vectors, and `--count 2` takes two of every kind, or three.
- `braggfit superspace-groups --in project.h5 --phase name` is for the space group of a phase in its own axes, with its wave
  if it is modulated.

**Symbols.** After the wave vector a symbol has a letter for each place of the average one: by which part of a turn the
phase goes, 0, s 1/2, t 1/3, q 1/4 or h 1/6, and one more for time reversal. There are letters for one wave and groups in
the axes of the tables. The origin along the wave decides between equal symbols, so a published list may write the same
group with other letters.

**Numbers.** The groups are worked out and not read from a table: their numbers are those of the list, not published ones.
In eight magnetic groups (BNS 3.4, 4.10, 6.21, 7.28, 10.47, 11.55, 13.72 and 14.82) the published table has one entry more
with one wave, which the axes a − 2c turn into another of its entries.

A phase takes one wave, and operations that are signed permutations of its axes. An AI client has `superspace_groups`, and
the window Tools, Space groups, where Use for gives one to a modulated phase.

## What a superspace group allows at a site

`braggfit modulated-site "-x1,x2,-x3,-x4,1; x1,x2,x3,x4+1/2,-1" --point "0 0.2 0"` prints what a superspace group lets the waves
of an atom be: the operations that keep its average position, for each harmonic the cosines and sines of position,
occupancy, displacement parameters and moment in the names of the parameters of a phase, how many parts are free, and the
waves of each equivalent atom.

`braggfit modulated-site --in project.h5 --phase name` does so for the atoms of a modulated phase, whose own waves then go
round the orbit in numbers.

- `--harmonics "1; 2"` takes other orders.
- `--amplitudes "D 1 0.01 0 0 0 0 0"` brings given ones to what the site allows: D for the position, O occupancy, B Uiso,
  U tensor and M moment, then the number of the harmonic, the cosines and the sines.
- All waves count from x₄ = k·r of the atom's own average position.
- Where an operation mixes axes of different lengths, those of the tensor hold for a phase, whose cell is known, and not
  for operations alone.
- The Legendre terms of a crenel are not told.

An AI client has `modulated_site`, and the window Tools, Space groups, Magnetic groups, where Waves in is for a phase and
operations of superspace bring the fields for a site.
