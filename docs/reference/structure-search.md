# Search for a structure

`braggfit search` looks for the positions of the atoms of one phase by simulated annealing. It can also look for magnetic
moments and for the waves of a modulated phase. The [guide](../guide.md) has a worked example.

- [How a search works](#how-a-search-works)
- [Input](#input)
- [Contacts](#contacts)
- [Annealing options](#annealing-options)
- [What is compared](#what-is-compared)
- [Several patterns](#several-patterns)
- [Magnetic moments](#magnetic-moments)
- [Waves of a modulated phase](#waves-of-a-modulated-phase)
- [Solutions](#solutions)
- [Window and AI client](#window-and-ai-client)

## How a search works

The search knows the cell, the space group and what the CIF says about element, occupancy and displacement of every
site. Coordinates in the CIF do not count, with two exceptions: an atom on a special position stays on it, and `around`
searches near a start.

1. The stages of the input come first, as Le Bail fits. The intensities of the last one are what the structure has to
   explain.
2. Rigid bodies move as a whole. A distance or angle inside one is searched only if it has limits.
3. A position tied to others in `[parameters]`, `set_parameters` or the table of parameters, as
   `"A/Si2/x" = { tie = "2 * {A/Si1/x} - {A/O1/z}" }`, is no variable of its own: it follows them. So the amplitudes of
   displacement modes, to which the positions are tied, are searched between their limits.

**Preferred orientation.** If the crystals are oriented, refine r of `march` or the harmonics with a phase of known
structure in the same specimen, or take it from another measurement, and leave it at this value: the intensities are
divided by it, with `profile` too. A Le Bail fit cannot tell it from the structure and holds it fixed.

## Input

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

With several phases or patterns, `phase` and `pattern` name the one meant.

`around` searches near a start that is known in part: atoms and centres of bodies, their angles and torsions as far as it
says, and a length or a bond angle within a body, if it is free in the project, by a quarter of the distance or 10°.

A saved project has no `[search]`; `--settings FILE` gives its fields.

## Contacts

What counts is the mean of (deviation/σ)². `weights = { valences = 0.5 }` in the options sets the kinds of contacts
against one another, `contact_weight` all of them against the data.

- **Angles and torsions** go by the nearest images. A torsion is positive when the last bond is turned clockwise from
  the first, seen along the middle one.
- **`coordination`** is the effective number, in which a farther neighbour counts for less (Hoppe, 1979).
- **`valences`:** leave them a `sigma` of about 1. A tight one keeps most runs from finding the structure.
- **`repulsion`** keeps ions of like charge apart: for each atom the sum of q₁q₂·(1/d − 1/reach) over its neighbours
  within `reach` (up to 4.5 Å) is held to 0, `sigma` in e²/Å.

`sums = [{ sum = { "A/O1/x" = 1, "A/O2/x" = -2 }, value = 0.11, sigma = 0.001 }]` in the options holds linear sums of
parameters that move by themselves, each like a contact. They come with the solution as restraints.

## Annealing options

How a run anneals is set in `options`:

| key | meaning |
|---|---|
| `first_temperature`, `cooling` | Temperature n is `first_temperature` · `cooling`ⁿ⁻¹. With a first temperature of 0 only moves for the better are taken. |
| `start = "present"` | Begins at the values of the project in place of random ones. |
| `steps = { "A/Pb/x" = 0.02 }` | The first step of a named parameter. The others begin at half the way between the limits. |
| `fixed_steps = true` | The steps stay. Otherwise they follow the share of the moves taken. |
| `temperatures` | A run ends after so many, |
| `last_step` (0.01) | or when all steps are below this part of the way between the limits, |
| `least_accepted` | or where no more than this share of the moves is taken. |
| `settling` | The first cycles of a temperature, which do not count in that share. |
| `trials = 5000` | Takes that many random structures in place of annealing and refines the best one of each run. |

## What is compared

**Intensities** of the last Le Bail stage are compared unless something else is asked for. Some lists give reflections
that were not observed as a value about 0 with a tiny σ. While the model is rough such lines outweigh all others and lead
the search astray; `equal = true` in `overlap` then lets every intensity count alike.

**The whole profile.** With `profile = true` a structure is compared with every point of the pattern in place of the
intensities, while the background, the peak shapes and the other phases stay as the Le Bail fit left them. That is
slower, but nothing is grouped or left out where reflections overlap. The misfit is then χ² of the profile over that
without the phase.

**A list of a crystal** as the pattern needs no Le Bail fit: its intensities are taken as they are, with twins, λ/2 and
the `transmission` of a white beam but without extinction, which only a search for moments with `atoms = true` follows.
The share of λ/2 stays at its value in every search: refine it afterwards. A list of a powder is not taken; it needs
`intensities`.

**Files.** An input with one of these needs no `[data]`, but then there is nothing to save, fit or plot.

| key | file |
|---|---|
| `intensities` | A title, the Fortran format of h, k, l, value and σ, and a line with the wavelength, 0 for \|F\|² or 1 for \|F\|, and 0 for a crystal or 2 for a powder; 1 there means that the values of overlapping reflections are sums of \|F\|. The line of a monochromator that a powder list may have after it is used; a μR is refused. |
| `points` | The `.spr` file that FullProf writes with such a list: every point of the profile as a sum over the reflections of the list. A search for moments takes it too, over the list that the pattern itself is. |

## Several patterns

One structure can be searched for that explains several patterns, of powders and crystals, X-rays and neutrons:

```toml
[search]
pattern = "x-rays"
[[search.beside]]                             # one for each further pattern
pattern = "neutrons"
weight = 0.5                                  # 1 without it, as for the pattern of [search]
profile = true                                # also intensities, points, overlap, cost and scale, each for this pattern alone
```

- The cost is the mean of those of the patterns by these weights. Each of them is about 1 for a structure that explains
  nothing, whatever the number of points or reflections, so at equal weights a pattern with many points does not outvote
  one with few. The contacts count once.
- The result tells the cost of each pattern too: one that stays high while the others are low speaks against the
  structure or that pattern.
- Search for moments with several patterns in the same way; one of X-rays needs `atoms = true` there.
- The extinction of each crystal is then searched where it has limits, as `n/A/extinction` for that of the pattern `n`.
  One without them stays at its value.
- The patterns with lines are fitted by Le Bail together, by `[[stage]]` too. Those that are lists are left out of this.

All this goes beyond FullProf, which searches with one pattern, and was checked on synthetic data only.

## Magnetic moments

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

- **Scale.** Intensities of moments alone tell their size only with a known scale, so refine it with the nuclear
  reflections first. Without `scale` it is fitted if some of the intensities are of nuclei, and kept if not.
- **`either`** is for coefficients that are purely real or purely imaginary.
- A powder pattern leaves much open, such as moments all turned about together: solutions that explain it equally well are
  named.
- The moments are searched by their components along the axes. One given by size and angles gets its size and angles back,
  but none of these can be tied.
- A file of `intensities` is for atoms only.
- A pattern of flipping ratios gives the moments too, by the mean absolute deviation unless `cost = "squares"`; the atoms
  have to stay.

**Domains.** The shares of magnetic domains stay as they are, unless `shares = true` in `[search.moments]`: then
`<phase>/domain2`, `…3` move with the moments, in 0 to 1 or their `limits`, and never make the first share negative.
Shares in `fixed` stay. Data that do not tell the domains apart, as those of opposite moments do not, are named in the
warnings, and so are solutions that differ only in which domain is called the first. This goes beyond FullProf, whose
search holds the shares, and was checked on synthetic data only.

**Atoms and moments together.** `atoms = true` in `[search.moments]` moves the atoms in the same runs, for a structure of
which neither the positions nor the moments are known:

```toml
[search]
limits = { "A/Mn1/z" = [0, 0.5], "A/Mn/mz" = [0, 5] }
moments = { atoms = true }
```

Then `[[search.contacts]]`, `around` and `[[search.bodies]]` count too, `same_within` is in Å again, and what is known
already is held by `fixed`. The extinction of a single crystal is searched as well where `limits` or the project give it
two limits, and stays at its value if not; that of Sabine is left out with a warning. Without `atoms` none of these has a
use.

## Waves of a modulated phase

With `[search.waves]` the average structure and the wave vector stay, and the waves of a `modulated` phase are searched:
of positions, occupancies and moments, and the crenels. Give the phase the waves that it may have, with coefficients 0,
and take the satellites into the data:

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

- Left out these are 0.05, 0.5, 10, fitted if some of the intensities are of main reflections, and 0.1.
- A crenel is searched over the whole period. Waves of displacement parameters stay, unless they have `limits`.
- The cost is [as above](#what-is-compared), over one pattern with a Le Bail fit, by `profile = true` too, or one that is
  itself a list.
- Descriptions that differ only by the origin along the fourth axis, or the axes of further wave vectors, are one
  solution. With several wave vectors a trial takes much longer.
- **No distance between atoms is looked at**, so check the shortest ones after it.
- The moments of a phase without `modulated` waves are for `[search.moments]`.

FullProf has no such search; this one was checked on synthetic data only.

## Solutions

Runs that end at the same structure, whatever its origin or hand, are one solution. A solution that several runs find is
one to believe; if only one run found the best, the exit code is 2.

`--save` takes the best over, or `--take N` the N-th, as one step of the history:

- The phase gets the scale that fits.
- `nearest`, `angle` and `torsion` contacts become restraints, in place of those of a solution taken before. Your own
  stay, unless they are of the same distance.
- What the Le Bail stages refined of the cell, the zero and the displacement comes along.
- The positions stay fixed until a stage frees them: `braggfit rietveld solved.h5 --stages FILE` takes a TOML file with only
  `[[stage]]`.

The solutions of a search are kept until the next search, so the second can be taken after the first was refined. A saved
project does not have them: take over what you want to keep, `list_snapshots` and History lead back to it. Without
`[data]` a solution taken over is kept only by writing out its structure.

## Window and AI client

**Window:** "Search for a structure" in the menu Tools. Choose phase and pattern and start it. It draws each solution and
warns when one run alone found the best. The solution is one step in History, and a button then frees its positions. The
`[search]` of an input that is opened fills the form.

**AI client:** `search` starts it and `take_solution` takes a solution over. `open_project` returns the `[search]` of an
input as the arguments for the tool. The stages are not run there: do that with `refine` first, else the intensities come
from a profile that does not fit.
