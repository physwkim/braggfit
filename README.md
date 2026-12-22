# hrpd-rs

Powder diffraction Rietveld and Le Bail refinement on merged patterns, on top of
[PhaseSmith](LICENSE-PhaseSmith). Design: [docs/design.md](docs/design.md).

```sh
cargo build --release
scripts/fetch-nist-660c.sh
hrpd=target/release/hrpd
$hrpd params   examples/lab6.toml
$hrpd calc     examples/lab6.toml --out calc.xy --data data.xy
$hrpd rietveld examples/lab6.toml --calc fit.xy --data used.xy
$hrpd lebail   examples/lab6-lebail.toml
scripts/validate-nist-660c.sh   # certified lattice parameter on all 20 specimens
scripts/validate-4b-sim.sh <dir>  # simulated 4B patterns (local data)
scripts/validate-reference.sh <dir>  # physics terms against independent tables (local data)
python3 -I scripts/validate-public.py <dir> [set …]  # published real patterns (local data)
```

`sampling` under `[data]` is required. `"point"` is a step scan. `{ bin_width = 0.010 }` is a histogram
such as mythen-reduce writes, and the model is averaged over each bin.

`hrpd params` lists every parameter by name. In `[parameters]` each one is fixed, free or tied:

```toml
[parameters]
"LaB6/*/uiso" = { min = 0.0, max = 0.05 }   # used when a stage frees it; `refine = true` frees it at once
"LaB6/B/x"    = { value = 0.1975, refine = true }
"pattern/H_L" = { tie = "pattern/S_L" }     # one name, times `factor`, plus `offset`
"CaF2/F/occ"  = { tie = "2 * {CaF2/Ca/occ} - 1" }
```

`*` stands for any text. A parameter takes the entry under its own name, else the one under the longest
pattern that matches it; two matching patterns of equal length are an error. A formula has numbers,
`{names}`, `+ - * /` and parentheses, and its parameters may themselves be tied. A free parameter must start
within its bounds; one that ends on a bound is marked and has no esd. Coordinates and cell
constants that the space group fixes are not parameters.

`anomalous = "table"` under `[[phase]]` adds f′ and f″ at every emission line, 0.103 to 4.133 Å, from
[EPDL2025](THIRD-PARTY-NOTICES.md). `anomalous = { Pb1 = [-4.0, 8.5] }` sets single atoms and takes the others
from the table; without the key both are zero. f′ contains the relativistic correction E_tot/mc²
(Kissel and Pratt 1990, the "3/5 Cromer-Liberman" value) and not the older 5/3 of it. Published
tables differ by up to 0.6 electrons for Pb and 0.3 for La even with the same correction. A line within
1 % or 100 eV of an absorption edge prints a warning, a line on the edge or outside the table is an error.

`[specimen.capillary]` with `mu_r = 0.7` (radius times the packed powder's absorption coefficient, 0 to 20)
corrects the absorption in a capillary; every emission line gets the same value. It appears as `pattern/muR`,
fixed: over a limited range of angles the scale and the displacement parameters imitate it.

`[specimen.plate]` with `mu_per_cm = 50.0` (of the packed powder) and, unless it is opaque, `thickness_mm = 0.2`
adds `pattern/mu` and `pattern/thickness`: the thin plate's loss of intensity at high angles, and with
`radius_mm` under `[instrument]` the transparency. That is a shift and an asymmetric broadening, for which every
line is calculated in layers. A shift alone is wrong by 1 % of the peak height at 100 cm⁻¹, a radius of 217.5 mm
and a FWHM of 0.11°, by 19 % at 20 cm⁻¹, and by less than 0.1 % only above some 400 cm⁻¹. The plate must hold the whole
beam at the lowest angle. `roughness = [0.4, 0.1]` adds `pattern/roughness_p` and `pattern/roughness_q`, the loss at
low angles by Suortti (1972); without it the surface is smooth.

`march = { direction = [0, 0, 1], r = 0.8 }` under `[[phase]]` adds March-Dollase preferred orientation as
`<phase>/march`. `direction` is the normal of the planes (h k l), and r describes the distribution of these normals
about the surface normal with `[specimen.plate]`, about the capillary axis with `[specimen.capillary]`. So r < 1
means platelets lying flat on a plate, while platelets along a capillary wall have r > 1.

`own_widths = true` under `[[phase]]` adds `<phase>/U` to `<phase>/Y` to the widths of the pattern, for phases that
differ in size or strain. With widths of every phase free, those of the pattern must be fixed.

`anisotropic = ["*"]` (labels, `*` for any) refines displacement tensors as `<phase>/<site>/u11` to `u23`, in Å²
and kept to the site symmetry; a CIF that gives Uani or Bani does so by itself. A tensor that is not positive
definite is reported.

Mixtures print weight fractions. `particle_um = 28.0` under every `[[phase]]` corrects them for microabsorption
(Brindley 1945). The sizes are never refined and change neither the fit nor any other value, so an assumed one goes
straight into the fractions. The correction holds for small contrast only; a warning says when it depends on the angle.

Rebin mythen-reduce data to 0.010° before refining: at 0.003° neighbouring bins of a merged 4B pattern
correlate by 0.4 and the esds are too small by a factor of about 1.3; at 0.010° the correlation is 0.07.

Exit code 0 is converged, 2 is any other refinement status, 1 is an error. A converged fit also
ends with 2 and `NOT A SOLUTION` when the peaks leave more than half of the misfit of the bare
background: the cell, the zero or the structure is wrong. `unexplained` prints that share.

Known limits:

- The axial profile (Finger, Cox and Jephcoat) covers the diffracted beam only. Without Soller slits
  that limit the incident beam, as on the SRM 660c diffractometer, `a` comes out about
  0.00017 Å high; simulation assigns 0.00013 Å of it to the incident beam.
- The axial profile is accurate to 0.1 % of the peak height only while its span at the lowest line is
  below 14 times the FWHM (PhaseSmith integrates it with a fixed 48 points). A refinement
  above that prints a warning.
- Esds assume independent bins and are not scaled for correlation.
- mythen-reduce shifts single lines by about 0.05–0.1 mdeg, depending on where its grid starts. In the
  simulated 4B pattern this moves `a` by about ±1 ppm, over ten times the esd.
- Brindley's correction depends on particle sizes that are rarely known. In the CPD round robin mixture 2 widths
  for each phase bring all weight fractions within the limits, with or without it. The correction alone brings
  corundum within them and puts brucite 0.4 wt% below.
- Where U, V, W leave no Gaussian width at some angle a refinement can creep: 65 iterations for one PbSO4
  case, which was within 0.02 esd of the end after 13.
- Bins wider than three times the narrowest FWHM are refused.
- Le Bail intensities cannot be negative. Many reflections near zero bias the cell and the widths by up
  to 0.5 esd; a refinement with intensities held at zero prints a warning. Tails of reflections outside the data are left out, so end the data between lines.

MIT OR Apache-2.0.
