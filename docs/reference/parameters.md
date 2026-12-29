# Parameters, restraints and rigid bodies

What is refined, what holds it, and what is known beforehand.

- [The parameters block](#the-parameters-block)
- [Bounds](#bounds)
- [Parameters without a slope](#parameters-without-a-slope)
- [Displacements and occupancies below zero](#displacements-and-occupancies-below-zero)
- [Held parameters](#held-parameters)
- [Amplitudes of modes](#amplitudes-of-modes)
- [Restraints](#restraints)
- [Rigid bodies](#rigid-bodies)

## The parameters block

`braggfit params` lists every parameter by name. In `[parameters]` each one is fixed, free or tied:

```toml
[parameters]
"LaB6/*/uiso" = { min = 0.0, max = 0.05 }   # used when a stage frees it; `refine = true` frees it at once
"LaB6/B/x"    = { value = 0.1975, refine = true }
"pattern/X"   = 0.012                       # the value alone
"pattern/H_L" = { tie = "pattern/S_L" }     # one name, times `factor`, plus `offset`
"CaF2/F/occ"  = { tie = "2 * {CaF2/Ca/occ} - 1" }
```

- `*` stands for any text. A parameter takes the entry under its own name, else the one under the longest pattern that
  matches it; two matching patterns of equal length are an error.
- A formula has numbers, `{names}`, `+ - * /` and parentheses, and its parameters may themselves be tied.
- Coordinates and cell constants that the space group fixes are not parameters.

## Bounds

A free parameter must start within its bounds. One that ends on a bound is marked with that bound or condition and has no
esd. `min` and `max` beside `tie`, or `from 0 to 1` at the end of a formula with braces, keep what comes out within limits.

## Parameters without a slope

One that starts where the pattern has no slope in it, as March's r at 1 along [111] of a cubic phase, waits until the others
gain less than 1 % of χ² a step and then moves to the better side. If neither is better it stays, without an esd, with a
warning. If the iterations end first, a warning gives the value that fits better.

## Displacements and occupancies below zero

A refined `uiso` or `occ` stops at zero unless its own `min` is below zero, as in `"g/O2/uiso" = { min = -0.02 }`; what is
tied to it may then go below zero too. A value fixed below zero is calculated as it stands. U_ij have no limit. A
displacement or an occupancy that ends below zero is not physical, and the result says so.

**Window:** `from -0.02` in the column of limits does the same. **AI client:** in `set_parameters`, `"min": -0.02`.

## Held parameters

Where the data do not determine a parameter apart from others, or step after step moves some of them far without a better
fit, one of them is held at its last sound value and the others converge. The result names it, without an esd, and what it
cannot be told apart from: `PbSO4/b_overall is held at 0.3, without an esd: the data do not determine it apart from …`.
Fix it, tie it or give it a restraint.

- The refinement ends as not converged only if nothing determined is left.
- Before it ends as converged, the held parameters are tried once more together with the others: one with which the sum of
  the weighted squares would fall by more than the reduced χ² (at least 1), the square of one esd, is refined again.
- One at a limit or far from its start is held too, and named, if the fit hardly changes on the way back.

## Amplitudes of modes

`amplitudes` under `[[phase]]` are for the modes of a distorted structure: with them positions, occupancies, displacements or
moments are refined as their values in the parent plus amplitude times component, each by a tie in `[parameters]`, as in
`"PbSO4/O1/x" = { tie = "0.32 + 0.7 * {PbSO4/amplitude_Q1}" }`. They are fixed at 0 until `[parameters]` says otherwise, are
the same for all patterns, and change nothing that is not tied to them.

## Restraints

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

With more than one phase, `phase = "A"` says whose atoms they are.

**In the results.** The R factors leave restraints out; the report prints each with its own χ². A Le Bail fit follows sums
alone, of the cell, the widths and what else it can refine.

**Weight by χ².** `restraints_by_chi2 = true` in `[model]` multiplies the weight of all restraints by the reduced χ² of the
patterns, as FullProf does and a converted `.pcr` asks for: in a fit with χ² = 9 they hold three times as tightly. The fit
is repeated until χ² and that weight agree. Without it they need weights with a scale, so not `weighting = "unit"`.

**Size of a moment.** `moment = "Fe1"`, the name of a magnetic atom, in place of a distance holds the size of its moment
(μ_B).

- With a propagation vector other than zeros and halves the size may change from cell to cell, and the root of its mean
  square over the cells is held: the moment itself in a round helix, 1/√2 of the largest in a sine wave. FullProf holds the
  real part there, which `real_part = "Fe1"` does, with `wave = 2` in the second wave.
- With basis vectors it is the size at the first image.
- Of a modulated moment it is the root of the mean square over x₄, for a crenel over the part where the atom is, and in a
  commensurate structure over the cells for the atom where the list has it; FullProf reads such a restraint and does not use
  it.

## Rigid bodies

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

- **Place.** In place of `along` and `beside`, `cartesian`, `spherical` or `z_matrix = [{}, { distance = 1.5 },
  { distance = 1.5, angle = 109, to = [0] }, { distance = 1.5, angle = 109, torsion = 120, to = [0, 1, 2] }]` and
  `angles = [θ, φ, χ]` place the atoms; an empty label is a point without one.
- **Parameters.** They are `<phase>/<body>/x|y|z|theta|phi|chi`,
  `<phase>/<body>/<atom>/distance|angle|torsion|theta|phi|x|y|z` and `<phase>/<body>/t11…s32`, as far as the symmetry of the
  centre leaves them free.
- **Motion.** `tls` also takes `uiso = { O1 = 0.005 }`, an isotropic U (Å²) that single atoms have beside the motion of the
  body; it is added to their U and is the parameter `<phase>/<body>/<atom>/uiso`. With one for every atom, the diagonal of T
  is not free beside them.

### Make a body from a structure

**Window:** a molecule becomes such a body from the picture of the structure. Click an atom, and "Whole molecule" takes all
that the drawn bonds lead to; Shift and click puts single atoms in or out. "Z-matrix" (also Tools > Fragment of a structure)
then shows distances, angles and the torsions about bonds outside rings, with the first atom chosen by itself or by you, and
"Add to the model" makes the rigid body with the atoms where they are. Images by symmetry are written with their operation,
`O2 -x+1,y,z`. The fragment is moved to where most of its atoms are those of the list, and an image is a point without an
atom in the body.

**Command line:** `braggfit fragment pbso4.h5 S --whole --without-bonds Pb-O --body so4 --save with-so4.h5` does the same: atoms
by their labels, an image as "O3 x,-y+1/2,z". What is printed as `[[body]]` goes into an input, and `--save` writes the project
with the body in it. **AI client:** `fragment`.
