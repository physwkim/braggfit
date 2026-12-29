# Widths, strain, size and shifts of a phase

Keys of `[[phase]]` that broaden or shift its reflections beside the widths of the [instrument](instrument.md). To see size
and strain from the peaks alone, see [Size and strain](peaks-and-indexing.md#size-and-strain).

- [All keys in one place](#all-keys-in-one-place)
- [Strain](#strain)
- [Size](#size)
- [Shifts](#shifts)
- [Rules for listed reflections](#rules-for-listed-reflections)
- [In one pattern alone](#in-one-pattern-alone)
- [Own widths of a phase](#own-widths-of-a-phase)
- [Single reflections](#single-reflections)

## All keys in one place

These keys of `[[phase]]` broaden, shift and weigh reflections by their direction:

```toml
strain = { start = 1e-3, mixing = 0.5 }      # Stephens (1999): PbSO4/s400, …, PbSO4/strain_mixing
correlated_strain = { components = [{ form = [1, 0, 0, 0, 0, 0], start = 1e-4 }], mixing = 0 }   # PbSO4/strain1
directed_strain = { parts = [{ law = { stretch = [1, 1, 0] }, start = 1e-3 }], mixing = 0 }   # PbSO4/strain_variance1
harmonic_strain = { start = 1e-3, order = 4, mixing = 0 }   # PbSO4/strain_0_0, …
size = { diameter = 500, mixing = 1.0 }      # Å, Scherrer constant 1: PbSO4/size_…, PbSO4/size_mixing
shifts = [{ cosine = [0, 0, 1] }, { form = 2 }]
texture_order = 6                            # spherical harmonics, PbSO4/texture_…; needs [specimen.…], or { order = 6, axis = "scattering_vector" }
extinction = { model = "empirical", start = 0.01 }   # PbSO4/extinction
becker_coppens = { part = "type_1", mosaic = 500, path = 1.5 }   # in its place: PbSO4/extinction_mosaic
b_overall = 0.0                              # Å², exp(−2B sin²θ/λ²): PbSO4/b_overall
own_shifts = true                            # PbSO4/zero + shift_cos_theta cos θ + shift_sin_2theta sin 2θ, degrees;
                                             # over times of flight or energies PbSO4/zero alone, µs or keV
own_shift_cos_2theta = true                  # the same + shift_cos_2theta cos 2θ
amplitudes = ["Q1"]                          # PbSO4/amplitude_Q1, an unknown for ties alone
```

Elsewhere: [texture](phases.md#preferred-orientation), [extinction](phases.md#extinction),
[`b_overall`](phases.md#displacements), [`amplitudes`](parameters.md#amplitudes-of-modes).

Terms that act alike must not be free together: `strain` and Y, `size` and X or an isotropic P.

## Strain

A phase takes one of `strain`, `correlated_strain`, `directed_strain` and `harmonic_strain`. `mixing` is the Lorentzian
share, `start` the strain Δd/d (rms) in every direction to start from.

### strain

The variance of the strain must not be negative in any direction, unless `<phase>/strain_mixing` is fixed at 0: then it adds
to U, V and W like any Gaussian width, only the total has to be positive at each reflection, and the result warns.

### correlated_strain

It takes the place of `strain` where fewer numbers than all of the Stephens coefficients describe the strain, or where some
are known.

- The variance of 1/d² is Σ Cᵢⱼ σᵢ σⱼ Qᵢ Qⱼ, and `form` is Q by its coefficients of h², k², l², kl, hl, hk: what 1/d² gains by
  one unit of the component, `[1, 0, 0, 0, 0, 0]` for the first coefficient of 1/d² and `[2/a², 0, 0, 0, 0, 0]`, written as
  a number, for Δa/a at right angles.
- `<phase>/strain1`, `strain2`, … are the standard deviations σ in units of 10⁻⁴, `<phase>/strain1_2`, … the correlations, 0
  to start from.
- A value of a σ below 0 or of a correlation outside -1 to 1 is an error, and a fit stops at these limits. Three
  correlations may each be within them and still give a reflection a negative variance; that is an error too, and a fit stays
  where the variance is not negative.
- The generalised strain parameters of a FullProf file, deviations and correlations of the lengths of the cell, are such
  components, and its generalised size is `size` with the shape `"quadratic"`. Both work over 2θ and times of flight here;
  FullProf reads the first without using them, and the second over times.

### directed_strain

It adds up parts with a direction each. `<phase>/strain_variance1`, `strain_variance2`, … are variances of Δd/d in units of
10⁻⁸, times the factor of the `law`:

| `law` | Factor |
|---|---|
| `{ stretch = [1, 1, 0] }` | cos⁴ φ of the angle φ to a lattice vector: a spread of the length along it |
| `{ cosine = [0, 0, 1] }` | cos² φ |
| `"uniform"` | 1 |
| `"l4"` | l⁴/N² |
| `"h2l2_k2l2"` | (h²l² + k²l²)/N² |
| `"h2k2"` | h²k²/N² |
| `"h2k2_k2l2"` | (h²k² + k²l²)/N², as the paper's eq. 14 prints the third part against its own derivation |
| `"h2k2_plus_k2l2_over_n2"` | h²k² + k²l²/N², as FullProf's strain model 9 has it |

N = h² + k² + l². `"l4"`, `"h2l2_k2l2"` and `"h2k2"` are meant for LaNi₅ (Thompson, Reilly & Hastings 1987): these may be
below 0 as long as the sum of all parts is not, the others may not. The last two of the table stand for the third part.
Factors are means over the equivalent reflections, so that two diagonals the symmetry exchanges are one part.

### harmonic_strain

It has the strain Δd/d (rms) itself as harmonics with the symmetry of the crystal up to the even `order`, as `size` has 1/D:
`<phase>/strain_0_0`, the mean, `strain_2_0`, … in units of 10⁻⁴. It must not be negative in any direction.

## Size

`size` takes `shape = { harmonics = 4 }` or `"quadratic"` for a size that depends on the direction, and `extra`, a list of

- `{ platelet = [0, 0, 1] }`,
- `{ needle = [0, 0, 1] }`,
- `{ rule = { coefficients = [1, -1, 0], modulus = 3, remainder = 1 } }`,
- `{ listed = { coefficients = [0, 0, 1], modulus = 2, remainder = 1 } }`, see
  [below](#rules-for-listed-reflections).

The sizes of several `rule` add up.

## Shifts

Shifts are `cosine` and `sine` (of the angle to a lattice vector, in degrees 2θ, µs or keV), `rule` like the one of `extra`,
or `form = 2` or 4, a form of that degree in h k l.

## Rules for listed reflections

FullProf asks its rules of one of the equivalent reflections alone, the one it lists. These entries do the same:

- `{ listed = { coefficients = [0, 1, 0], modulus = 3, remainder = 1 } }` in `shifts`. Of several `listed` ones the first that
  holds is the only one that counts, and one whose sum is 0 ends the search.
- `{ listed_form = [1, 1, 1, 0, 0, 0] }` in `shifts`, one value times these multiples of h², k², l², kl, hl and hk
  (`<phase>/shift_form1`).
- `listed` in `extra` of `size`: the first that holds counts alone, even if its `<phase>/size_rule1`, … is 0.

With `signs = [1, 0, -1]` in it, h, k and l of that reflection must have these signs as well, 0 for an index of 0.

They are refused where the choice of FullProf is not known, as on rhombohedral axes.

**Satellites.** `"satellites"` among the rules stands for every satellite of a modulated phase. A satellite follows a rule if
the main reflection that it is listed by does: the FullProf manual gives its rules for h k l alone and says nothing of
satellites.

## In one pattern alone

With several patterns the strains, `size` and `shifts` can be those of one alone, in place of those of the phase:
`broadening.<phase> = { harmonic_strain = { start = 1e-3, order = 4, mixing = 0 } }` under `[[pattern]]`, where one strain
replaces all that the phase has.

## Own widths of a phase

`own_widths = true` under `[[phase]]` is for phases that differ in size or strain. What it adds starts at 0 and adds to the
values of the pattern:

| Pattern | Parameters |
|---|---|
| over 2θ | `<phase>/U` to `<phase>/Y` |
| over energies | `<phase>/sigma0` to `<phase>/gamma1` |
| time of flight | `<phase>/sigma0` to `<phase>/gamma2`, the alpha, beta and kappa of the pulse and, where the pattern has one, the absorption |

With widths of every phase free, those of the pattern must be fixed. `own_line_widths = [2]` adds `<phase>/U2`, `<phase>/V2`
and `<phase>/W2`, for the second emission line of this phase alone.

## Single reflections

`single = [[1, 0, 1], [2, 0, -1]]` gives these reflections and their equivalents parameters of their own. All show what a rule
has to describe.

| Parameter | 2θ | Time of flight | Energies |
|---|---|---|---|
| `<phase>/variance_1_0_1`, Gaussian | deg² | µs² | keV² |
| `<phase>/lorentzian_1_0_1`, FWHM | degrees | µs | keV |
| `<phase>/shift_1_0_1` | degrees 2θ, up to 1° either way | µs | keV |
| `<phase>/rise_1_0_1`, `<phase>/fall_1_0_1` | | 1/µs | |

- The first two add to the widths and may be negative while the widths of the reflection in total are not.
- A positive shift is to the later time or the higher energy.
- Rise and fall add to the rates of the pulse; the sums must be positive.
- A phase whose `shape` is `pseudo_voigt` or `split_pseudo_voigt` has `<phase>/fwhm_1_0_1` (degrees, µs or keV) and
  `<phase>/eta_1_0_1` too, which add to the FWHM and to η, held between 0 and 1. With the split shape they are those of the
  low side, and `<phase>/fwhm_right_1_0_1` and `<phase>/eta_right_1_0_1` those of the other.
- A reflection that only the magnetic structure of the phase has can be one of them; patterns of X-rays then go without it.
