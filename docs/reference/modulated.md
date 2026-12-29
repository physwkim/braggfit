# Modulated structures

Waves of occupancy, position, displacement and moment, with one, two or three wave vectors.

- [One wave vector](#one-wave-vector)
- [Two or three wave vectors](#two-or-three-wave-vectors)
- [Which satellites](#which-satellites)
- [Crenels](#crenels)

## One wave vector

A phase can have waves of occupancy, position and moment along one vector k, or along [two or three](#two-or-three-wave-vectors),
in X-ray and neutron patterns; X-rays do not see the moments. It has main reflections at h and satellites at h ± n k.
`[phase.magnetic]` cannot stand beside it:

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

**The waves.** Every wave is cosine · cos(2π n x₄) + sine · sin(2π n x₄) with x₄ = k·r, where r is the average position of the
atom in its own cell, not the cell at R as in `[phase.magnetic]`: the same moments are there real + i · imaginary =
(cosine + i · sine) · exp(−2πi k·x), with x the atom's position in the cell. A commensurate wave has x₄ = k·r + `phase`, and k is
no parameter.

**Operations.** Without x₄ the operations must be the space group of the CIF. Without an operation that turns x₄ round, the data
do not determine where an incommensurate wave starts: fix one of its parts.

**Parameters.** Only those that the operations leave free exist.

| Parameter | Of |
|---|---|
| `<phase>/kx` to `kz` | the wave vector |
| `<phase>/<atom>/occ_c1`, `occ_s1` | occupancy |
| `x_c1`, `x_s1` and so on | position |
| `<phase>/<atom>/uiso_c1` or `u11_c1` and so on | displacement |
| `mx` to `mz` | the mean moment |
| `mx_c1`, `mx_s1` | the waves of the moment |

## Two or three wave vectors

An incommensurate structure can have two or three wave vectors:

```toml
[phase.modulated]
wave = [0.23, 0.1, 0]
further_waves = [[-0.23, 0.1, 0]]    # one or two more
harmonics = [[1, 0], [0, 1], [1, 1]] # how often each vector is in harmonic 1, 2, …; without it each is there by itself
period = { incommensurate = { order = 2 } }  # satellites up to |m| + |n| = 2
operations = ["-x1,1/2+x2,1/2-x3,x5,x4,1"]  # two that the axis exchanges; x₅ = k₂·r, x₆ = k₃·r
```

- Entry n of `occupancy`, `position`, `displacement` and the `waves` of a moment is then cosine · cos(2πX) + sine · sin(2πX)
  with X the sum of x₄, x₅ and x₆ that entry n of `harmonics` counts.
- Where the operations exchange wave vectors, one of them follows from the other and only its components are parameters; else
  those of the second and third are `<phase>/kx_2`, `kx_3` and so on.
- An atom whose site exchanges two harmonics needs both of them, and they are refined as one.
- Reflection lists number the satellites by the sum |m| + |n|, −1 being the opposite of 1.
- Such a phase cannot be commensurate.

## Which satellites

`satellites = [[1, 0], [0, 1]]`, with one wave vector `[[1], [3]]`, leaves a pattern of the satellites up to `order` only these,
their opposites and those that the operations take them to. They keep their numbers.

Without `atoms`, for a phase with `lebail = true` or in the file of `braggfit lebail`, `[phase.modulated]` gives the places of the
satellites up to `order` alone, less those that the `operations` forbid, and their intensities come from the data. With time
reversal in one of the `operations` those that only moments give are among them.

## Crenels

An atom with a `crenel` is there only for x₄ from `centre` − `width`/2 to `centre` + `width`/2, in periods, and its occupancy is
that inside. Entry n of the crenel's `position` and `displacement` is multiplied by the Legendre polynomial P_n(t), where t goes
from −1 to 1 across the crenel (Petříček, van der Lee and Evain, Acta Cryst. A51 (1995) 529). Its parameters are
`crenel_centre`, `crenel_width`, `x_l1`, `uiso_l1` and so on.

- **Commensurate.** Centre and width are no parameters, as cells enter and leave the crenel in steps.
- **Symmetry that moves it.** Where the symmetry of the site moves the crenel, the site is the mean over the operations that
  keep it: with x₄ reversed about 0 and a centre of 0.2 that is one atom of half the occupancy at 0.2 and one at −0.2, and where
  the two overlap they add up. On the few centres that the symmetry leaves in place there is one crenel, and `crenel_centre` is
  no parameter.
- **Several wave vectors.** With `further_waves` a crenel goes by x₄ too, or by the sum that its `along` counts,
  `along = [1, 1]` for x₄ + x₅: the atom is there where that sum is within `centre` ± `width`/2, whatever the rest is. One of the
  numbers has to be 1 or −1. FullProf stops at a crenel in a phase with several wave vectors.
