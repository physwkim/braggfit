# BraggFit

BraggFit refines crystal structures against powder diffraction patterns, by the Rietveld and the Le Bail method. It is
for beamline users and anyone else with a merged pattern: X-rays or neutrons, by angle, time of flight or energy. There
is a window, `braggfit-gui`, and a command line, `braggfit`; an AI client can work in the same project beside you.

![A mixture of two phases refined in the window](docs/guide/mixture.png)

## Install

Take the programs for Linux, Windows or macOS from the [release page](https://github.com/physwkim/braggfit/releases) and unpack them,
or build them with Rust 1.101 or newer and a C compiler:

```sh
cargo install --locked braggfit                  # the command line
cargo install --locked braggfit --features gui   # with the window
```

The programs are not signed, and the window was not tried on Windows and macOS yet: see the [notes](CHANGELOG.md).

## Build and first run

In a copy of this repository, with the same Rust and C compiler; the script needs `curl` and `python3`. It fetches
a public pattern of the NIST standard LaB6.

```sh
cargo build --release --features gui
scripts/fetch-nist-660c.sh
braggfit=target/release/braggfit
$braggfit rietveld examples/lab6.toml --save lab6.h5
target/release/braggfit-gui lab6.h5
```

The last line opens the result in the window. On a bare server the window needs some
[system libraries](docs/reference/window.md#system-libraries); the command line does not. For your own data press "New…" in
the window and choose the pattern and a CIF file.

## What it can do

- Rietveld and Le Bail fits of several phases and several patterns together, with weight fractions
- Corrections for capillaries and flat plates, texture, size and strain, extinction, stacking faults
- Restraints, rigid bodies, ties and limits
- Magnetic and modulated structures, magnetic space groups, representations
- Peak search, indexing, space groups, propagation vectors
- Atom positions and magnetic moments from the intensities
- Series of files against temperature or time
- Single-crystal intensities, flipping ratios, pair distribution functions G(r)
- Structures in 3D, density maps, bond valences, CIF files and reports
- PCR files of FullProf in and out; SHELX, PowderCell and GSAS files in

## Documentation

- **[User guide](docs/guide.md)** ([PDF](docs/guide.pdf)): from the first refinement to your own data. Start here.
- **[Reference](docs/reference/README.md)**: every command, key, unit and default, by topic.
- [Design](docs/design.md): how the program is built (in Korean).

## Limits

BraggFit takes merged patterns only, no detector images, and in published test cases a few values lie outside the expected range:
see the [known limits](docs/reference/validation.md) before you rely on a result.

## Licence

MIT ([LICENSE-MIT](LICENSE-MIT)) or Apache-2.0 ([LICENSE-APACHE](LICENSE-APACHE)), as you choose. BraggFit is built on PhaseSmith
([MIT](LICENSE-PhaseSmith)); the data and code of others are listed in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).
