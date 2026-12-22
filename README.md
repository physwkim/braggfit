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
$hrpd lebail   <project.toml>
scripts/validate-nist-660c.sh   # certified lattice parameter on all 20 specimens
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

MIT OR Apache-2.0.
