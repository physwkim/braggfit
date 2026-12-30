# Third-party notices

## PhaseSmith

MIT, see [LICENSE-PhaseSmith](LICENSE-PhaseSmith).

`crates/braggfit-engine/src/electrons.rs` is adapted from `electron.rs` and `scattering.rs` of its crate `phasesmith-crystallography` at
commit `9cb95c2140b9f3b80ec638218982ae1afdda1b10`, <https://github.com/CPrescher/PhaseSmith>, which release 0.9.0 does not have yet.
Modified: only the amplitudes of neutral atoms and the relativistic mass are taken, and the table is a text file.

## Anomalous scattering factors: EPDL2025

`crates/braggfit-engine/data/anomalous.txt` is adapted from the Evaluated Photon Data Library EPDL2025,
part of EPICS2025, by D. E. Cullen, distributed by Lawrence Livermore National Laboratory:
<https://nuclear.llnl.gov/EPICS/ENDF2025/EPDL2025.ALL>. The table is not covered by the MIT or Apache-2.0
licence of this repository but by the licence of its source, which the EPICS site states as "The EPICS
library is provided under the terms of the Creative Commons license" with the text of the "Creative
Commons Attribution 4.0 International Public License" (CC BY 4.0),
<https://creativecommons.org/licenses/by/4.0/legalcode>.

That licence permits sharing adapted material and asks for the following in its Section 3(a)(1): "identification of the creator(s) of the
Licensed Material", "a notice that refers to this Public License", "a notice that refers to the
disclaimer of warranties", "a URI or hyperlink to the Licensed Material", and to "indicate if You
modified the Licensed Material".

Modified: f″ was computed from the tabulated photoelectric cross sections and f′ from f″ by
`scripts/anomalous_table.py`, and the atomic masses were converted from neutron masses to u; the
library's own form factors are not used. The material comes as is,
without warranties of any kind, as Section 5 of the licence sets out. Neither the author nor LLNL
endorses this program.

## X-ray form factors: Waasmaier and Kirfel, from XrayDB

The form factors f₀ of atoms and ions are those of D. Waasmaier and A. Kirfel, *Acta Cryst.* A51 (1995)
416–431, <https://doi.org/10.1107/S0108767394013292>, for sin θ/λ up to 6 Å⁻¹. They are compiled into
PhaseSmith from `data_sources/waasmaeir_kirfel.dat` of XrayDB, <https://github.com/xraypy/XrayDB>. Its
licence file states: "To the extent possible, and unless otherwise stated, the database files, data
sources, and documentation files here are placed in the public domain, using the Creative Commons 1.0
Universal (CC0 1.0) Public Domain Dedication below."

## Electron scattering factors: Lobato and Van Dyck, from diffBloch

`crates/braggfit-engine/data/electrons.txt` has the parameters of neutral atoms from H to Lr of I. Lobato and D. Van Dyck, *Acta Cryst.*
A70 (2014) 636–649, <https://doi.org/10.1107/S205327331401643X>. They are those of `src/diffBloch/core/data/lobato.json` of diffBloch,
<https://github.com/Differentiable-Electron-Crystallography/diffBloch>, at commit `745a7579c51ff3b39a02496c11de1ef177320ded`, which
PhaseSmith has too. Modified: written as a table of text, the numbers unchanged.

```text
MIT License

Copyright (c) 2026 diffBloch contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## Neutron scattering lengths: periodictable

The bound coherent scattering lengths are those PhaseSmith compiled from `periodictable/nsf.py` of
periodictable by P. Kienzle, <https://github.com/python-periodictable/periodictable>, at commit
`182ef63a9ec118ef725aae5bb81860f4ba0fb573`. Its LICENSE.txt states "Periodictable is in the public domain."
and the file itself "This program is public domain". The file names as its source the tables of the
Atomic Institute of the Austrian Universities, with later measurements.

## Covalent radii: periodictable

The covalent radii that say what is drawn as a bond, and how large an atom is drawn, are those of B. Cordero et al., *Dalton Trans.*
(2008) 2832–2838, <https://doi.org/10.1039/b801115j>, taken from `periodictable/covalent_radius.py` of periodictable at the commit
above, whose file states "This program is in the public domain". The colours of the elements are our own.

## Extinction after Becker and Coppens: bc-extinction-paper

The coefficients of both forms in `crates/braggfit-engine/src/becker_coppens.rs`, and the 36 reference values of its tests, are taken
from the files `src/bcextn/curves.py`, `recipes/bc2025.py` and `data/bcdata_*table1pts.json` of the repository of T. Kittelmann, D. D. DiJulio, S. Xu and
J. I. Márquez Damián, <https://github.com/tkittel/bc-extinction-paper>, at commit `316d98b0b78efb39f4763ff60eb7cbd383aa7773`, under Apache-2.0
([LICENSE-APACHE](LICENSE-APACHE)). Modified: the formulas are written anew in Rust, with derivatives. The papers are
"Revisiting Becker-Coppens (1974)", *Acta Cryst.* A82 (2026) 163–178, by the same authors, and P. J. Becker and P. Coppens,
*Acta Cryst.* A30 (1974) 129–147, <https://doi.org/10.1107/S0567739474000337>, whose coefficients the older form has.

## Wavelengths of X-ray tubes

The measured wavelengths of Kα1, Kα2 and Kβ of nine anodes and of Lα1 of tungsten are those that R. D. Deslattes et al., *Rev. Mod.
Phys.* **75** (2003) 35–99, <https://doi.org/10.1103/RevModPhys.75.35>, give, looked up one by one in NIST's X-ray Transition Energies
Database (SRD 128), <https://www.nist.gov/pml/x-ray-transition-energies-database>. No file of the database is contained.

## Fonts: epaint_default_fonts

The package is `(MIT OR Apache-2.0) AND OFL-1.1 AND Ubuntu-font-1.0`; the licence texts are in its folder `fonts`. The
plots of the MCP server use only Hack (MIT, copyright 2018 Source Foundry Authors; with parts of Bitstream Vera Sans Mono,
copyright 2003 Bitstream Inc., Bitstream Vera License). `braggfit-gui` contains all of them: Hack, Ubuntu Light (Ubuntu Font
Licence 1.0), Noto Emoji (SIL Open Font License 1.1) and emoji-icon-font (MIT, copyright 2014 John Slegers).

## tiny-skia

BSD-3-Clause:

```text
Copyright (c) 2011 Google Inc. All rights reserved.
Copyright (c) 2020 Yevhenii Reizner All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

  * Redistributions of source code must retain the above copyright
    notice, this list of conditions and the following disclaimer.

  * Redistributions in binary form must reproduce the above copyright
    notice, this list of conditions and the following disclaimer in
    the documentation and/or other materials provided with the
    distribution.

  * Neither the name of the copyright holder nor the names of its
    contributors may be used to endorse or promote products derived
    from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## mimalloc

Compiled into every program through the packages mimalloc and libmimalloc-sys, themselves under MIT.

```text
MIT License

Copyright (c) 2018-2025 Microsoft Corporation, Daan Leijen

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## roxmltree

braggfit-pcr reads XML with roxmltree by Yevhenii Reizner, <https://github.com/RazrFalcon/roxmltree>, under MIT
or Apache-2.0.

## Other packages of braggfit-gui

egui, eframe, wgpu, winit, rfd and rsplot are under MIT or Apache-2.0. Among the packages they need, foldhash, slotmap and
zlib-rs are under Zlib, libloading under ISC, and yoke and zerofrom under Unicode-3.0.
