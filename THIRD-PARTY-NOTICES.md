# Third-party notices

## PhaseSmith

MIT, see [LICENSE-PhaseSmith](LICENSE-PhaseSmith).

## Anomalous scattering factors: EPDL2025

`crates/hrpd-engine/data/anomalous.txt` is adapted from the Evaluated Photon Data Library EPDL2025,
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

## Neutron scattering lengths: periodictable

The bound coherent scattering lengths are those PhaseSmith compiled from `periodictable/nsf.py` of
periodictable by P. Kienzle, <https://github.com/python-periodictable/periodictable>, at commit
`182ef63a9ec118ef725aae5bb81860f4ba0fb573`. Its LICENSE.txt states "Periodictable is in the public domain."
and the file itself "This program is public domain". The file names as its source the tables of the
Atomic Institute of the Austrian Universities, with later measurements.
