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
```

Exit code 0 is converged, 2 is any other refinement status, 1 is an error. A converged fit also
ends with 2 and `NOT A SOLUTION` when the peaks leave more than half of the misfit of the bare
background: the cell, the zero or the structure is wrong. `unexplained` prints that share.

Known limits:

- The axial profile (Finger, Cox and Jephcoat) covers the diffracted beam only. Without Soller slits
  that limit the incident beam, as on the SRM 660c diffractometer, `a` comes out about
  0.00017 Å high; simulation assigns 0.00013 Å of it to the incident beam.
- Lattice bounds are enforced; bounds on other parameters are only checked afterwards.
- The form factors carry no anomalous terms f′ and f″.
- The axial profile is accurate to 0.1 % of the peak height only while its span at the lowest line is
  below 14 times the FWHM (PhaseSmith integrates it with a fixed 48 points).
- The model is evaluated at the bin centres, not averaged over the bin. With 0.010° bins and a
  0.0105° FWHM this moves x(B) of LaB6 by -0.0014 and its Uiso by +0.0005; with 0.003° bins by nothing.
- Esds assume independent bins. At 0.003° neighbouring bins of a merged 4B pattern correlate by 0.4,
  and the esds are too small by a factor of about 1.3.
- Le Bail intensities cannot be negative. Many reflections near zero bias the cell and the widths by up
  to 0.5 esd. Tails of reflections outside the data are left out, so end the data between lines.

MIT OR Apache-2.0.
