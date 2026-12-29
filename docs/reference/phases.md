# Phases: atoms, scattering, texture, extinction

The keys of `[[phase]]`, except those that [broaden or shift](broadening.md) its reflections and those of
[magnetic and modulated](magnetism.md) structures.

- [What a CIF gives](#what-a-cif-gives)
- [Symmetry without a symbol](#symmetry-without-a-symbol)
- [Displacements](#displacements)
- [Anomalous scattering](#anomalous-scattering)
- [Form factors](#form-factors)
- [Electrons](#electrons)
- [Atoms spread over a shell or a body](#atoms-spread-over-a-shell-or-a-body)
- [Preferred orientation](#preferred-orientation)
- [Factors of single reflections](#factors-of-single-reflections)
- [Layers without order](#layers-without-order)
- [Extinction](#extinction)
- [Intensities from a file](#intensities-from-a-file)
- [Le Bail fit of one phase](#le-bail-fit-of-one-phase)
- [Which intensities are extracted](#which-intensities-are-extracted)
- [Weight fractions](#weight-fractions)

## What a CIF gives

- The X-ray form factor is that of the ion a CIF names (`Pb2+`, `O2-`). An ion that is not in the table counts as the neutral
  atom, with a warning. Neutrons see the nucleus alone.
- A CIF without atoms serves `braggfit lebail` only.
- An atom that cannot be read (an occupancy below zero, a coordinate that is no number, no label) is refused with its
  values; none is left out.
- A displacement below zero is kept as it stands and named; refine it from zero or with a lower limit of its own.
- What else the reader takes otherwise than it is written is said when the phase is added, when a saved project is opened and
  with every result.

A phase can also start from [other files](import-export.md#structures-from-other-programs).

## Symmetry without a symbol

`symmetry = ["C", "-x,-y,-z", "x,-y,z+1/2"]` under `[[phase]]` gives the phase the smallest space group with these operations
and lattices in place of that of the CIF, for settings without a symbol. Any axes will do, such as those of a primitive cell
or with a mirror `z,y,x`: the first constants of the cell are then parameters and the others follow.

## Displacements

**Anisotropic.** `anisotropic = ["*"]` (labels, `*` for any) refines displacement tensors as `<phase>/<site>/u11` to `u23`, in
Å² and kept to the site symmetry; a CIF that gives Uani or Bani does so by itself. A tensor that is not positive definite is
reported.

**Overall.** `b_overall` comes on top of the displacements of the atoms, is one parameter for each pattern
(`<pattern>/PbSO4/b_overall` with several) and may be below zero. Refined together with the displacements of all atoms it is
not determined: one of them is [held](parameters.md#held-parameters).

## Anomalous scattering

`anomalous = "table"` under `[[phase]]` adds f′ and f″ at every emission line, 0.103 to 4.133 Å, from
[EPDL2025](../../THIRD-PARTY-NOTICES.md). `anomalous = { Pb1 = [-4.0, 8.5] }` sets single atoms and takes the others from the
table; without the key both are zero. A line within 1 % or 100 eV of an absorption edge prints a warning, a line on the edge
or outside the table is an error.

**Which f′ this is.** f′ contains the relativistic correction E_tot/mc² (Kissel and Pratt 1990, the "3/5 Cromer-Liberman"
value) and not the older 5/3 of it. Published tables differ by up to 0.6 electrons for Pb and 0.3 for La even with the same
correction. Chantler's (FFAST) is the lowest of them near 8 keV: for Ce at 1.5405 Å it lies 0.18 below ours, and the
dispersion integral of its own f″ lies 0.19 above its f′. The nuclear Thomson term −Z²m/M (−0.013 for Ce), which FFAST lists
apart, is not in f′.

## Form factors

X-ray form factors come from the table of Waasmaier and Kirfel, by element and charge. `form_factors` under `[[phase]]` sets
them by atom:

- `O1 = { gaussians = { terms = [[a, b], …], constant = c } }` for f₀ = Σ a exp(−b s²) + c with s = sin θ/λ (Å⁻¹),
- `O1 = { table = [[s, f₀], …] }`, joined by a spline.

f′ and f″ stay those of `anomalous`. `form_factors.<phase> = { … }` under `[[pattern]]` holds for that phase in that pattern
alone, in place of those of the phase; so does `lengths.<phase> = { … }` for [neutrons](data.md#neutrons).

## Electrons

`radiation = "electron"` is for intensities of electron diffraction, scattered once (kinematical); it needs no `polarization`.
Neutral atoms scatter with the amplitudes of Lobato and Van Dyck (2014). What an ion differs by from the atom, and a form
factor given by hand, go in by the formula of Mott and Bethe, f = (Z − f₀)/(8π²a₀s²), and all of them with the relativistic
mass at the wavelength of the first line. Structure factors are in Å.

## Atoms spread over a shell or a body

**Shell.** `shells = { C1 = { radius = 3.55, order = 10 } }` spreads an atom over a sphere about its site, as in a molecule
that turns; its occupancy is then the number of atoms on the sphere. `<phase>/C1/radius` can be refined, and with an `order`
above 0 the coefficients `shell_…` of those harmonics of the density up to it that the symmetry of the site allows. Their
mean square over the sphere is 1. It works for X-rays and neutrons, beside moments and waves too; an atom with a moment of
its own cannot be one.

**Body.** These fill a body evenly instead:

- `C1 = { ball = { radius = 3.5 } }`
- `{ ellipsoid = { radii = [3, 4, 5], z = [0, 0, 1], x = [1, 0, 0] } }`
- `{ cylinder = { radii = [3, 4], length = 10, z = …, x = … } }`

`radius_1` to `radius_3` are its semi-axes and `z` and `x` the lattice vectors along its last axis and towards its first.
`{ thinning_ball = { radius = 3.5 } }` has a density that falls as (1 − r/radius)² from its centre. A body of lower symmetry
than its site lies in every way the site allows, in equal parts.

## Preferred orientation

**March-Dollase.** `march = { direction = [0, 0, 1], r = 0.8 }` under `[[phase]]` adds `<phase>/march`. `direction` is the
normal of the planes (h k l), and r describes the distribution of these normals about the surface normal with
`[specimen.plate]`, about the capillary axis with `[specimen.capillary]`. So r < 1 means platelets lying flat on a plate,
while platelets along a capillary wall have r > 1.

`axis` in `march` chooses the axis itself, whatever the specimen:

- `axis = "scattering_vector"`, which FullProf always takes,
- `"spindle"`,
- `axis = "beam"` for a powder pressed along the beam, as in an anvil cell.

**Several directions, exponential law.**

```toml
# several directions side by side: PbSO4/pole1, PbSO4/pole2, … and PbSO4/pole_share1, …
texture = { density = "march", parts = [{ direction = [0, 0, 1], coefficient = 0.8, share = 0.6 }], rest = { direction = [1, 0, 0], coefficient = 1.0 } }
oriented = [0, 0, 1]       # leaves only the reflections of these planes
```

What the shares leave belongs to `rest`, and without it lies at random. `density = "exponential"` takes G of exp(G α²) as the
coefficient, α in radians from the axis and G < 0 for platelets on a plate; it is divided by its mean over all directions, so
that it does not change the scale.

**Spherical harmonics.** `texture_order = 6` refines `<phase>/texture_…` and needs a `[specimen.…]` or an axis:
`{ order = 6, axis = "scattering_vector" }`. It also works over times of flight and energies, at the one angle of the bank or
detector; FullProf stops there. A fit with `texture_order` prints the texture index and the lowest density of the
distribution, with a warning if that is negative.

## Factors of single reflections

`reflection_factors = { name = "known.hkl" }` in `[data]` multiplies the intensities of single reflections of a phase, for a
texture that was measured on its own or any other known correction.

- Each line has h, k, l and the factor, and counts for all equivalents; the indices of a satellite are not whole.
- `{ name = [[0, 0, 1, 0.8]] }` gives them in place.
- Reflections that are not in the list keep their intensity, and a warning names them.
  `{ name = { list = "known.hkl", only_listed = true } }` leaves them out of the pattern instead, and an extraction gives
  them nothing.

## Layers without order

`turbostratic = { stacking = "c", layers = 15 }` is for layers that lie on each other at random, as in smectites (Ufer et al.
2004). The cell of the phase is then 15 layer spacings long along c and holds the atoms of one layer, whose rods are summed at
the points l/15. Of the reflections 0 0 l only the orders of the spacing are left, as strong as in the ordered crystal. The
scale and the weight fraction are those of one layer to a cell.

Give the phase widths above the distance between two points of a rod, about λ/(c cos θ), or a longer cell; otherwise the
points show as ripples. `broadening = 2` in the table does that for each reflection off the axis: a Gaussian width of its own,
besides the others, whose FWHM is twice the distance to the next point of its rod.

Layers with stacking faults have a [page of their own](layers.md).

## Extinction

`extinction` and `becker_coppens` take each other's place.

### extinction

| Model | Formula | Parameter `<phase>/extinction` |
|---|---|---|
| `model = "empirical"` | \|F\|² is divided by (1 + 0.001 X \|F\|² λ³ / sin 2θ)^½ | X |
| `model = "sabine"` | T. M. Sabine, R. B. Von Dreele and J.-E. Jørgensen, *Acta Cryst.* A44 (1988) 374–379, for a powder whose crystallites all have one size | D² (µm²), D the edge of a cube; for a sphere of diameter D it is (3D/4)², for a cylinder (8D/3π)² |

Sabine's is for neutrons, or X-rays polarised perpendicular to the plane of diffraction; a fit with other X-rays says so.

### becker_coppens

The extinction of P. J. Becker and P. Coppens, *Acta Cryst.* A30 (1974) 129–147 and 148–153, in a crystal of spherical
crystallites: |F|² is multiplied by y_p y_s. `part` says what there is, and takes only the keys it needs:

| `part` | Meaning | Keys |
|---|---|---|
| `primary` | within the crystallites | `radius` |
| `type_1` | secondary by their mosaic spread | `mosaic`, `path` |
| `type_2` | secondary by their size | `radius`, `path` |
| `both` | primary, and secondary of both causes | all three |

- `radius` is the radius r of the crystallites (µm, `<phase>/extinction_radius`).
- `mosaic` is g of the mosaic spread (1/rad, `<phase>/extinction_mosaic`).
- `path` is the mean way of a ray through the crystal in mm, one for all reflections, and stays fixed.
- `distribution` is that of the mosaic spread: `lorentzian`, the default, of a full width of 0.318 / g radians, `gaussian`, of
  0.626 / g, or `fresnel`.

The definitions are those of the second paper: x_p = 3/2 (λ r |F| / V)² and x_s = λ³ |F|² T ψ / V², ψ being g / sin 2θ for
type 1 and r / λ for type 2. X-rays take the mean over both directions of polarization. The absorption must be weak, and there
is no anisotropic form.

**Which solution.** `solution = "2026"`, the default, is the solution by T. Kittelmann, D. D. DiJulio, S. Xu and J. I. Márquez
Damián, *Acta Cryst.* A82 (2026) 163–178, of the same equations, whose coefficients come from their repository
<https://github.com/tkittel/bc-extinction-paper>. `solution = "1974"` is the fit printed in 1974, which other programs use.
Against the integral itself it is off by up to 0.02 at 2θ = 0; at 180° by up to 0.04 for x ≤ 1, and beyond it by 0.12 at x = 3
and 0.28 at x = 10 for primary extinction, for which its formula breaks down there. A fit with it names the reflections for
which it is off by more than 5 %.

## Intensities from a file

`intensities = { path = "h.int", amount = "area" }` under `[[phase]]` puts the reflections of a file in the place of its atoms,
so that only scale, cell and profile are refined. The file has two title lines, then h k l multiplicity value.

| `amount` | Value |
|---|---|
| `"area"` | as extracted, corrections included |
| `"strength"` | multiplicity × \|F\|² |
| `"amplitude"` | \|F\| |
| `"reduced_amplitude"` | \|F\| of the primitive cell without the centre of symmetry |

`intensities.<phase> = { … }` under `[[pattern]]` does so for one phase in one pattern, each from its own file. A fit names the
reflections the file lacks; a mixture with such a phase has no weight fractions.

A converted `.pcr` whose `Jbt` is 3 or −3 brings such a file along, also one named by `FILE_HKL`; its space group then replaces
that of the `.pcr`, and its cell too where the two are far apart, as in FullProf.

## Le Bail fit of one phase

`lebail = true` under `[[phase]]` lets `braggfit rietveld` take the intensities of this phase from the data and those of the other
phases from their structure: for an impurity whose cell is known and whose atoms are not. Its scale, atoms and moments cannot
be refined then, and the mixture has no weight fractions.

The phase may have satellites or a magnetic group. `moments = { atoms = [] }` gives a wave vector without moments, in this case
for X-rays as well. Such a wave vector is one of the centred lattice of the phase, unless `operations` give a centring
translation another sign. With the wave vector 0 and the `operations` of a magnetic group the reflections are those of both
groups, each by its own extinctions, and the list says which are magnetic and which are the sum of the two; `nuclear = false`
leaves the magnetic ones alone.

## Which intensities are extracted

`extraction` beside `lebail`, or in the file of `braggfit lebail`, says which of these intensities the data give, as the options
of a Pawley fit do:
`extraction = { region = [20, 60], only = "satellites", held = "known.hkl", overlap = { within = 0.3, spread = 1.4 } }`.

| Key | Meaning |
|---|---|
| `region` | only reflections inside it are taken from the data |
| `only` | only one kind: `"main"`; `"satellites"`, to which those of moments alone belong; or `"magnetic"`, also those at the place of a nuclear one. A kind that the phase cannot have is refused. |
| `held` | areas that stay as they are everywhere: a list of `[h, k, l, area]` or a file with these on each line |
| `listed = "take.hkl"` | only these reflections and their equivalents: a file with h, k and l on each line, or `listed = [[1, 0, 0]]`. A warning names those that the data do not have. |
| `start = "start.hkl"` | where the division of overlaps begins, or in place `start = [[3, 3, 3, 1.0], [5, 1, 1, 3.0]]` |
| `overlap` | a restraint on near neighbours |

- Reflections outside `region` or not of the kind `only` keep the area `held` for them, and have none without one.
- `start` is by areas or by multiplicity × |F|² in any unit: reflections at one place, between which the data cannot tell,
  keep this ratio, and without it they have equal areas.
- `overlap` restrains neighbours nearer than `within` (here 0.3 FWHM) to |F|² that differ by about `spread` (1.4) times their
  mean, the spread that chance gives without a centre of symmetry; the data still overrule it.
- `overlap = { within = 0.1, weight = 1.0 }` instead is the restraint of FullProf's Pawley program (`Overlap_Fraction`,
  `Restraint_Weight`): stiffer the closer two reflections are, neighbours or not, and measured against what the data say of
  each. Its FWHM leaves out the size, strain and own widths of the phase.
- What lies in `region` and what is near enough for `overlap` go by the refined cell: the fit is repeated until they stay.

## Weight fractions

Mixtures print weight fractions. Their esds take the whole covariance of the fit, so those of two phases are equal.

`particle_um = 28.0` under every `[[phase]]` corrects them for microabsorption (Brindley 1945). The sizes are never refined and
change neither the fit nor any other value, so an assumed one goes straight into the fractions. The correction holds for small
contrast only; a warning says when it depends on the angle.
