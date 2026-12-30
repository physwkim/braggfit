# braggfit-gui

The window of [BraggFit](https://github.com/physwkim/braggfit), which refines crystal structures against powder diffraction patterns of X-rays and neutrons, by
the Rietveld and the Le Bail method.

![A mixture of two phases refined in the window](https://github.com/physwkim/braggfit/raw/main/docs/guide/mixture.png)

```sh
cargo install --locked braggfit braggfit-gui
```

You need Rust 1.95 or newer and a C compiler. A Linux server without a desktop lacks some
[system libraries](https://github.com/physwkim/braggfit/blob/main/docs/reference/window.md#system-libraries). The window was not tried on Windows and macOS yet.
The [user guide](https://github.com/physwkim/braggfit/blob/main/docs/guide.md) starts with a first refinement.

Licence: MIT or Apache-2.0, as you choose; the data and code of others are listed in `THIRD-PARTY-NOTICES.md`.
