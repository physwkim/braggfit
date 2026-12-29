# Magnetic structures

Moments, form factors, representations and what the result says of them. Waves of position and occupancy, and magnetic
superspace groups, are under [modulated structures](modulated.md). To look for moments, see the
[structure search](structure-search.md); for the magnetic groups of a structure, see
[symmetry](symmetry-and-cells.md); to hold the size of a moment, see [restraints](parameters.md#restraints).

- [Before you start](#before-you-start)
- [The magnetic block](#the-magnetic-block)
- [Refine moments step by step](#refine-moments-step-by-step)
- [Form factors](#form-factors)
- [Densities with a direction](#densities-with-a-direction)
- [Orbitals](#orbitals)
- [A magnetic CIF](#a-magnetic-cif)
- [How moments are described](#how-moments-are-described)
- [Helices and cones](#helices-and-cones)
- [Basis vectors](#basis-vectors)
- [Widths and limits of the magnetic lines](#widths-and-limits-of-the-magnetic-lines)
- [Representations](#representations)
- [What the result says](#what-the-result-says)

## Before you start

- A magnetic refinement starts from a nuclear one whose scale, cell and widths have converged. The scale stays free: the
  moment is measured against it.
- No table of magnetic form factors is shipped, because its licence is not settled;
  `scripts/fetch-magnetic-form-factors.sh` fetches one to `data/magnetic-form-factors/`.
- For moments in a phase of their own (`nuclear = false`), tie cell and scale to the nuclear phase; with a cell n times as
  large, its scale is that of the nuclear phase / n². Such a phase has no weight fraction and is not in X-ray patterns.
- Of an incommensurate wave the data do not determine the common phase angle: fix one component, such as `my` for a helix
  along c.
- `extinction` takes the nuclear and the magnetic |F|² at one place together, also for a list of a crystal that names the
  magnetic part of a wave k = 0 alone.

## The magnetic block

A phase of a neutron pattern can have a magnetic structure, whose intensity adds to the nuclear one with the same scale, cell,
positions, occupancies and displacements:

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

## Refine moments step by step

### Window

1. The step Phases has "Magnetic structure of …" under each phase of a neutron pattern.
2. Enter k, then take a representation of an atom's site with "Use this representation", or give moments by atom.
3. Choose the table of form factors and enter the ion: until then it is 1 at every angle and the moment comes out wrong, which
   the window says beside the field.
4. Free the coefficients in the step Atoms and refine.

"given by" changes an atom between components, size and angles, and helix at the moment that it has; its new parameters start
fixed. Atoms that are tied to it change with it and get ties that say the same. Where no such ties exist, only this atom
changes and a note names the ties that were lost.

"Random moments" gives the atoms moments of random directions to start from, up to the size beside it; each click gives others.

### Command line

Put `[phase.magnetic]` in the input and free the moments after the scale:

```toml
[[stage]]
free = ["A/scale", "pattern/background/*"]
[[stage]]
free = ["A/Mn/m*"]
```

`braggfit params` lists the components that the operations leave free, `braggfit rietveld … --save fit.h5` keeps the result.

`braggfit random-moments fit.h5 phase --size 4 --save start.json` gives the atoms random moments between a half of this size (μB)
and all of it, others with another `--seed`. The refined parameters of the moments change, or where none is refined all that
are not tied; atoms tied to others follow them.

### AI client

1. `representations` with `{ "atom": "Mn1", "k": [0, 0, 0.5] }` lists them.
2. `set_model` takes one as `"magnetic": { "waves": [[0, 0, 0.5]], "moments": { "representations": [{ "site": "Mn1", "number": 1,
   "form_factor": { "table": "magnetic_form_factors.json", "ion": "Mn3+" }, "start": 2.0 }] } }`, with the table in the folder
   that the server was given.
3. Then `set_parameters` with `"refine": true`, `refine` and `get_result`.

- An atom takes `"form": "spherical"` or `"form": "helix"`, and a moment `{ "real": { "size": 3.8, "theta": 90, "phi": 30 } }`
  or `{ "size": 3, "isize": 2, "theta": 60 }`.
- Another `form` (`"components"` for neither) in the structure that `list_models` shows keeps the moment and changes the atoms
  that are tied to it in the same way, with their ties.
- `random_moments` with `{ "phase": "A", "size": 4, "seed": 2 }` gives a random start.

## Form factors

A form factor of one's own is `form_factor = { table = [[0, 1], [0.05, 0.99], …], ion = "Mn3+" }`: pairs of sin θ/λ in Å⁻¹ and
the value, with a natural cubic spline in (sin θ/λ)² through them; `ion` may be left out. The table has to reach every magnetic
reflection, else the calculation is refused. The field "ion" of the window takes it as `Mn3+: table 0 1, 0.05 0.99, …`.

In place of the table of an ion, `form_factor = { slater = { power = 4, zeta = 8 } }` is the density rⁿ exp(−ζr) with the
parameter `zeta`.

The project file keeps the coefficients of the form factor and the name of its ion, not the table.

## Densities with a direction

A density that depends on the direction in the atom has `multipoles = { table = "…", ion = "Mn3+", orders = [2, 4] }` beside
`form_factor`, for an atom or a site of basis vectors: 1 + Σ C y with the harmonics y that the symmetry of the site allows
(mean square 1), whose form factor has iˡ C ⟨jₗ⟩ y(Q) added to it (Brown, International Tables C, 6.1.2).

- The orders are 2, 4 and 6 and the coefficients are the parameters `<phase>/<name>/multipole_<l>_<m>`, from 0.
- On a cubic site the one of order 4 is C = 0.4364 (5γ/2 − 1) with the share γ of the electrons in e_g (Weiss & Freeman, J.
  Phys. Chem. Solids 10 (1959) 147).
- The direction of the moment is the same in the whole atom.
- The moment of a modulated atom takes the same settings; its density is the same all along the wave, under the symmetry that
  the site has at every x₄. FullProf has no such density for a wave.

`multipoles` may also be a list, whose entries are

- such a table,
- `{ isotropic = { table = "…", ion = "Mn3+", orders = [2] } }` for C ⟨jₗ⟩ without a direction (parameter `isotropic_<l>`),
- `{ slater = { order = 3, power = 4, zeta = 8 } }` for rⁿ exp(−ζr) in place of a table (Hansen & Coppens, Acta Cryst. A34
  (1978) 909), with ζ in Å⁻¹ the parameter `multipole_zeta_<l>`. Its order goes from 0, a second spherical part, to 6, odd ones
  included.

Coefficients of order 0 count in the moment: it is (1 + C) times the parameter.

## Orbitals

Orbitals are the density of one electron, |Σ c R(r) y_m|², normalized:

```toml
form_factor = { orbitals = { degree = 2, radial = { hydrogen = { shell = 3, zeta = 8 } }, coefficients = [
  { m = 0, real = 1 }, { m = 2, real = 0.3, imaginary = 0.1 } ], axes = [[0, 0, 1], [1, 0, 0]] } }
```

- **`degree`** is 1, 2 or 3; m > 0 has cos mφ, m < 0 sin |m|φ, so 0, 1, −1, 2, −2 of degree 2 are z², xz, yz, x²−y², xy.
- **`axes`** are lattice vectors along z and towards x, or the labels of the atoms that they point to, `axes = ["O1", "O2"]`:
  the nearest O1, and the nearest O2 more than 30° from the line of z; of several as near the first by the operations of the
  group, and `axes = ["O1 x,y,z+1", "O2"]` names another one. The vectors are taken once from the positions given, and stay
  when the atoms are refined.
- **`radial`** is `{ table = "…", ion = "…" }`, `{ hydrogen = { shell, zeta } }` with ζ = Z/(n a₀), or
  `{ slater = { power, zeta } }`, R going as rⁿ exp(−ζr).
- **`s`**: `s = { radial = …, real = 0.2 }` mixes an s orbital in.
- **Parameters.** The first coefficient sets the scale; the others are the parameters `orbital_<m>`, `orbital_i_<m>` (only with
  `imaginary`), `orbital_s`, `orbital_i_s`, `zeta` and `zeta_s`. The mean over the orientations that the symmetry of the site
  makes of them counts.

**Window:** fields for all of this stand below the ion of a moment: "density" for the function or the orbitals, typed by their
names (`z² 1, xz 0.5 0.1`), and "add function" for more in `multipoles`.

## A magnetic CIF

The CIF of a phase can be a magnetic one (`.mcif`, with a magnetic space group): cell, atoms, operations and moments come with
it, in its own cell and so with k = 0, or in the OG setting with the k that the file names. One with a magnetic superspace group
and up to three wave vectors gives `[phase.modulated]`: waves of moment, position, occupancy and displacement parameters, and
crenels.

It names no form factors: give them by atom, else they are 1 at every angle, which every front end warns of when the file is
read.

```toml
[[phase]]
name = "A"
cif = "a.mcif"
magnetic_form_factors = { Mn1 = { table = "magnetic_form_factors.json", ion = "Mn3+" } }   # in place of [phase.magnetic]
```

Files with two or more wave vectors, with sawtooth functions, Legendre polynomials or other functions than waves and crenels, or
with Cartesian or spherical components are refused.

## How moments are described

The moment in the cell at R is real · cos(2π k·R) + imaginary · sin(2π k·R), without a conjugate added or a factor of 2.

**Components** are along unit vectors parallel to a, b and c. The parameters are `<phase>/<name>/mx` to `mz`, `ix` to `iz` (with
`_2` for the second k) and `<phase>/kx` to `kz`; only those that the operations leave free exist.

**Size and angles.** With `real = { size = 3.8, theta = 90, phi = 30 }`, or with `form = "spherical"` (or `spherical = true`)
beside `moments`, the parameters are the size and the angles in degrees instead: `<phase>/<name>/size`, `theta` and `phi`, and
`isize`, `itheta` and `iphi` of the imaginary part. So a size can be fixed and the angles of two atoms tied.

- x is along a, y in the plane of a and b and z across it; θ is from z, φ from x towards y.
- Where the operations leave an axis there is a size alone, negative for a moment against it, and where they leave a plane one
  angle.
- An angle that means nothing, φ of a moment along z or both of a moment of size 0, stays where it is, without an esd, and the
  fit says so. One that the powder does not tell, as φ in a uniaxial crystal, ends the fit as not determined by the data.

## Helices and cones

`moments = [{ size = 3, isize = 2, theta = 60, phi = 30, chi = 0 }]`, or `form = "helix"` beside moments by components, is a
moment that goes round: the real part has the length `size`, the imaginary part `isize`, and the two stay at right angles in the
refinement. `theta` and `phi` are the angles of the axis across both, `chi` turns both about it; a negative `isize` goes round
the other way.

- Tie `isize` to `size` for a circular helix. There `chi` is only the phase of the wave: with one atom, or the same one for all,
  keep it fixed.
- A moment whose parts are not at right angles is refused, and so is a site whose operations leave neither all six components
  nor one plane for both parts.
- Beside a helix, a wave that is its own opposite, as `[0, 0, 0]`, has the size, `theta` and `phi` of its one part: tied to the
  axis of the helix, they make a cone.
- A cone of a `.pcr` file (`Jbt` 5) becomes that where its axis is refined; FullProf takes the same codewords, but its steps did
  not reach a known axis in our trials.
- The search for moments (`braggfit search`) takes components or sizes and angles, not a helix.

## Basis vectors

In place of `atoms`, `modes` takes basis vectors: `images`, and `modes = [{ amplitudes = […], real = 1 }]` with [re, im] of three
components for each image; their coefficients are `<phase>/<name>/c1` and `s1` for the imaginary part.

## Widths and limits of the magnetic lines

| Key | Under | Effect |
|---|---|---|
| `magnetic_widths = true` | `[[phase]]` | adds `<phase>/magnetic_U`, `_W`, `_X`, `_Y` and `_shift` for the magnetic lines alone |
| `satellite_widths = true` | `[[phase]]` | also with `[phase.modulated]`, adds `<phase>/satellite_size1`, `…2`: 1000/D (Å⁻¹) of the length D over which a wave keeps its phase, one for each k or for each harmonic, which broadens the satellites alone |
| `smallest_magnetic_d` | `[data]` | like `smallest_d`, leaves out only what the moments scatter below it, with `[phase.magnetic]` |
| `smallest_satellite_d` | `[data]` | with `[phase.modulated]`, leaves out only the satellites below it: 1/(2 s) for a limit s of sin θ/λ |

In the window and in `set_model` these are the corrections `magnetic_lines`, `satellite_size`, `smallest_magnetic_spacing` and
`smallest_satellite_spacing`.

## Representations

`braggfit representations model.toml --atom Mn1 --wave 0,0,0.5` prints the list of representations. It starts with a table to print:
for each operation its symmetry element and the matrix of every representation. A number other than 0, ±1 and ±i has a letter
there, `a*` is its complex conjugate, and below stand the values, where possible as a formula such as exp(2πi/3) or
exp(2πi(kz/2)). MCP answers with the same as `elements`, `matrices` and `constants`, and the window has the matrices beside the
characters and "Copy the table" for all of them.

**Shifts in place of moments.** With `--displacements`, `"displacements": true` over MCP or the box in the window it has the
basis vectors of shifts of the atoms, which are polar vectors, as for a phonon or a structure that a wave of shifts distorts.
Nothing is refined along them directly: MCP adds each as the `position` wave that an atom of `modulated` takes, for a shift of
1 Å.

### Numbers and phases as in a paper

The numbers and phases follow a paper if you give what it has.

**A table of irreducible representations** is a JSON file
`{ "operations": ["x,y,z", "-x,-y,-z"], "representations": [[[[1]], [[-1]]]] }`: the operations that keep k, and for each
representation a unitary matrix by rows for each of them, with `[real, imaginary]` for a complex number. The matrices have to
multiply as the operations do, with exp(2πi k·t) for a lattice translation t; those of a table with the other sign are the
complex conjugates. An input file of BasIreps (`.smb`) with a block `LITTLE_GROUP` does as well in its place; the positions of
its `SUBL` are given as below.

**The sublattices** are numbered by the positions of the atom and its equivalents, in the order and the cells wanted; those left
out come after them.

| Where | How |
|---|---|
| Window | both above the list |
| MCP | `irreps` (the file or its content) and `sublattices` in `representations` and beside the `number` that `set_model` takes |
| Command line | `--irreps own.json` and `--sublattices "0.9 0.8 0.7; 0.1 0.2 0.3"` |

## What the result says

These stand in the part Result below the plot, in `get_result` and in `braggfit rietveld`.

**Warnings**, named before the R values: a site without a form factor, a moment that is zero within its esd, one above that of
the free ion by more than its esd, and coefficients correlated by more than 0.9.

- For moments in waves the largest along the wave counts, or the largest that occurs if the wave is commensurate.
- The free ion has g·J for 4f and 5f and 2S for 3d by Hund's rules, with the element and charge of the table's ion that the form
  factor is of, or else those in the CIF; without a charge, or for another ion, nothing is compared.
- The files of a sequence do not have these checks.
- A problem leads to what it names: "Show" in the window opens the step of that parameter, and over MCP `show` holds it in the
  form that `point_at` takes.

**Net moment** of a phase whose moments have the period of the lattice: the sum over the cell in μB with its components along a,
b and c, for a structure given by its atoms the share of one general position of the magnetic group (its asymmetric unit), and
the magnetisation in kA/m. The esds take in the correlations and ties of the moments, not the occupancies and the cell. A wave
with another period leaves nothing over the crystal and is not listed.

**R values of phases** are under [results](results.md#r-values).
