# BraggFit

BraggFit refines crystal structures against powder diffraction patterns of X-rays and neutrons, by the Rietveld and the
Le Bail method. This package holds its command line, `braggfit`, and `braggfit-pcr`, which reads and converts control files
of FullProf. The window is the package `braggfit-gui`.

```sh
cargo install --locked braggfit braggfit-gui
```

You need Rust 1.95 or newer and a C compiler. Built programs are on the [release page](https://github.com/physwkim/braggfit/releases).

- [User guide](https://github.com/physwkim/braggfit/blob/main/docs/guide.md)
- [Reference](https://github.com/physwkim/braggfit/blob/main/docs/reference/README.md)
- [Known limits](https://github.com/physwkim/braggfit/blob/main/docs/reference/validation.md)

Licence: MIT or Apache-2.0, as you choose; the data and code of others are listed in `THIRD-PARTY-NOTICES.md`.
