# Changes

## 0.2.0

The twelve crates of 0.1.0 are one: `braggfit`, with the library, the command line and the window. Their items are in modules of the same names, so `braggfit_engine::Setup` is now `braggfit::engine::Setup`. The `braggfit-*` crates get no further versions.

`cargo install --locked braggfit` installs `braggfit` and `braggfit-pcr`; `cargo install --locked braggfit --features gui` the window `braggfit-gui` too. The programs work as in 0.1.0.

Know before you use it:

- The window was not tried on Windows and macOS yet, only on Linux.
- The programs are not signed, so Windows and macOS warn before the first start.
- The Linux programs need glibc 2.35 or newer (Ubuntu 22.04, Debian 12). The window needs some [system libraries](https://github.com/physwkim/braggfit/blob/main/docs/reference/window.md#system-libraries).
- In the checks against published data six values lie outside the expected range: see the [known limits](https://github.com/physwkim/braggfit/blob/main/docs/reference/validation.md#results-outside-their-allowed-range).

## 0.1.0

The first release: Rietveld and Le Bail refinement of merged powder patterns, X-rays or neutrons, in a window (`braggfit-gui`), on the command line (`braggfit`) and beside an AI client. `braggfit-pcr` reads and converts control files of FullProf. The [README](https://github.com/physwkim/braggfit#readme) lists what they can do.
