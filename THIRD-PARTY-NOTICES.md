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
