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
$hrpd lebail   <project.toml>   # single wavelength, no axial or displacement term
scripts/validate-nist-660c.sh   # certified lattice parameter on all 20 specimens
```

Exit code 0 is converged, 2 is any other refinement status, 1 is an error.

Known limits:

- Le Bail reports no uncertainties, and often stops at `max_iterations`: PhaseSmith
  asks every extracted intensity to settle to 1e-6.
- On LaB6 with a 4.15 Å starting cell, 5 of the 20 patterns fall into a false minimum;
  start within 0.05 % of the cell.
- Lattice bounds are enforced; bounds on other parameters are only checked afterwards.

MIT OR Apache-2.0.
