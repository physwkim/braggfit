#!/usr/bin/env python3
"""Refine public patterns, which are not part of the repository, and compare with published values.
About one minute for all sets on 32 cores.

  python3 -I scripts/validate-public.py <directory> [--keep DIR] [pbso4] [lab6] [nac] [capillary] [cpd] [ceo2] [ndb4] [feso4] [nacl] [ba2coge2o7]

Sources, paths below <directory>, and what is allowed, written down before the first run:

pbso4      pbso4-hill-round-robin/PBSO4.XRA. Every value within the range of the X-ray participants of
           the round robin, Hill (1992) J. Appl. Cryst. 25, 589, Table 7. Judged with f′ and f″; the
           same refinement without them is printed.
           With PBSO4.CWN, D1A neutrons of 1.909 Å, refined alone and together with the X-rays:
           alone, every value within the range of the neutron participants, same table. Together,
           with one structure and a cell for each wavelength as given out: each cell within the range of
           its column; the oxygen coordinates, which the neutrons fix, within the neutron range; Pb, S
           and the displacements, whose two columns differ by more than their esds, between the
           lowest and the highest limit of both.
           With the three S-O distances of PBSO4.XRA held to 1.473 ± 0.01 Å, the grand mean of sulfate
           minerals by Hawthorne, Krivovichev & Burns (2000) Rev. Mineral. Geochem. 40, 1, on X-ray data
           with f′ and f″: each distance within 0.03 Å of it, the oxygen atoms closer to the mean
           neutron positions of Table 7 (rms over their coordinates, in Å) than without restraints,
           every coordinate still within the X-ray range, and Rwp at most 0.1 % higher.
lab6       11bm-fitpeaks/11bmb_3844.fxye, SRM 660a: a = 4.1569162 Å ± 50 ppm, which is an error of
           0.001° at 20°, that of the line check in its SOURCE.md. x(B) = 0.1993 ± 0.0015.
nac        nac-11bm/11BM_NAC.fxye with NAC.cif: a ± 50 ppm, coordinates ± 0.002 (the reference has
           more data). The CaF2 fraction is only printed. Judged with anisotropic displacements,
           which the reference has too; the same refinement with isotropic ones is printed.
capillary  absorption-mud-zenodo16900908/data, Chen et al., arXiv:2504.12499: a trend only, its μR are not
           certified. The authors' own correction and ours differ by 2 % at most. The displacement
           parameters rise with μR, and our correction of the uncorrected file gives that of the
           file the authors corrected within 5 % of the effect.
cpd        cpd-qpa-round-robin/data/cpd-2.prn, textured brucite: with March-Dollase every weight fraction
           is within the range of the better half of the participants, Scarlett et al. (2002)
           J. Appl. Cryst. 35, 383, Table 4. Without it the fractions and Rwp are worse.
           Judged with X and Y of its own for each phase, before and after the Brindley correction
           with the particle sizes the round robin states, Madsen et al. (2001) J. Appl. Cryst. 34,
           409. The same with one peak shape for all is printed.
ceo2       ceo2-size-strain-round-robin/data, stephsh.xy and stephbr.xy, X3B1: the widths of the instrument from
           the annealed sample, the rest from the broadened one, against Balzar et al. (2004) J. Appl. Cryst.
           37, 911, Table 4: size 236 Å ± 5 %, strain (2.3 ± 0.5)e-4, Gaussian to Lorentzian breadth of the
           size 0.84 ± 0.05. The strain is Lorentzian, as theirs for this instrument. Printed: the same
           with a Gaussian strain, and the annealed sample without asymmetry. As in the paper: three
           background terms, surface roughness, fully polarized beam.
ndb4       ndb4-zenodo11297311/data, WISH at ISIS, times of flight, run 48231 at 25 K without magnetic order,
           Khalyavin et al. (2024) Phys. Rev. B 109, L220411. Banks at 58, 90, 122 and 153°, 11B, a second phase NdB6. Refined
           together: Nd x within 0.001 and the B coordinates within 0.003 of the single crystal of
           Salamakha et al. (2001) J. Alloys Compd. 316, 4 (COD 1511491), a and c within 0.5 % of it, every
           bank with Rwp of 10 % at most. Each bank alone: coordinates within 0.003 of the joint ones.
feso4      cod-2216658, 922 merged F² of a crystal, Mo Kα, Weil (2007) Acta Cryst. E63, i192, refined with the
           weights given there from atoms moved by 0.01 and displacements of 0.012 Å²: every coordinate and
           displacement within 3 of its published esds, R1 of the reflections above 2σ within 0.005 of the
           published one. The list is corrected for extinction, whose published value it thus cannot test.
nacl       sxtal-xray-nacl-cod2108652, 1714 F² of a crystal, not merged, Mo Kα, Tsirelson & Stash (2020) Acta
           Cryst. B76, with the weights given there from displacements of 0.012 Å²: both displacements within 3
           of their published esds, R(F) and wR(F²) within 0.003 of the published 0.0152 and 0.0347. This list
           too is corrected for extinction. With the correction undone by the published coefficient, 0.210(5),
           and the F²calc of the list, the refinement has to give the same, and that coefficient within 3 esds.
           So this tests our expression against theirs, not the coefficient against raw data.
ba2coge2o7 sxtal-neutron-ba2coge2o7-cod2300614, 552 F² of a crystal, neutrons of 0.793 Å, Sazonov et al. (2016)
           J. Appl. Cryst. 49, 556, with the weights and scattering lengths given there, from atoms moved by 0.01
           and displacements of 0.012 Å²: 33 coordinates and displacements within 3 of their published esds,
           R(F) and wR(F²) within 0.003 of the published 0.0164 and 0.0420. The F²calc of this list are those of
           the published structure without extinction, so it is refined without; the paper used 551 of the 552.

Weights: PBSO4.XRA and cpd-2.prn hold integers whose variance is their mean (1.02 and 1.02 of it),
so they are raw counts. PBSO4.CWN gives means Y over N counters, N from 1 to 10, so σ = √(Y/N), as Hill
has it; the scatter in quiet stretches is 0.56 of that variance on average. The 11-BM files have esds. The capillary files hold processed intensities
without esds and get the square root of the uncorrected intensity, times the correction.

Changed after the first run: the limits on R of nacl and ba2coge2o7, from 0.005 to 0.003; the capillary weights, which were one and so differed between a
corrected and an uncorrected file; a displacement factor put into the capillary patterns, as
refined values ended at zero. The CaF2 of
nac was to be 5 to 15 wt% ("about 10 %" in the tutorial, which also refines neutron patterns); its
lines in this pattern ask for 1.4.
With isotropic displacements z(F2) of nac was 0.00002 beyond its limit, and with one peak shape for all
phases the corundum of cpd 0.2 wt% beyond; both were judged so until the program had the features
named above. The limits are the first ones.
The first neutron fits had isotropic displacements, Rwp 3.33 % where 1.94 % is expected, and O3 y 0.0002
beyond its limit. With anisotropic ones, 2.17 %, they are judged now and miss two limits, O2 x by 0.0001
and 0.0002 and O3 y by 0.00004 and 0.0001, that is by 0.4 to 2 esd. The range is that of participants who
mostly had isotropic ones; the number of background terms, 5 to 20, moves O3 y by 0.0003.
The size ratio of ceo2 was 0.76 in the first run and misses its limit, 0.79. Other backgrounds, ranges and the
annealed sample without asymmetry move it between 0.755 and 0.80; the instruments of the paper have 0.70 to 1.01.
It then had 8 and 12 background terms and no roughness, and U(Ce) of the annealed sample ended at zero. The
refinement of the paper lifts that and gives about 0.77. Its sample shift does not change the ratio, and its
transparency refines to none. A third of the χ² of the annealed sample comes from lines up to 0.003° off their
places, most at 43 to 46°, which no parameter of the model describes.
The a of ndb4 misses its limit in the first run: 7.218 Å, which is 0.56 % above that of the single crystal, 7.1775 Å.
Brunt et al. (2019) Crystals 9, 211 have 7.21993(3) and 4.10330(2) Å at room temperature. The calibration of the
other banks is refined against that of the one at 153°, the only one given out that can be held.
"""

import argparse
import math
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parent.parent
MASS = {"H": 1.008, "O": 15.999, "F": 18.998, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Ca": 40.078, "Zn": 65.38}


def cif(name, group, cell, sites):
    """Sites are label, element, x, y, z, B."""
    keys = "length_a length_b length_c angle_alpha angle_beta angle_gamma".split()
    lines = [f"data_{name}"]
    lines += [f"_cell_{key} {value}" for key, value in zip(keys, cell)]
    lines += [f"_symmetry_space_group_name_H-M '{group}'", "loop_"]
    lines += [f"_atom_site_{key}" for key in "label type_symbol fract_x fract_y fract_z U_iso_or_equiv".split()]
    for label, element, x, y, z, b in sites:
        lines.append(f"{label} {element} {x} {y} {z} {b / (8 * math.pi**2):.6f}")
    return "\n".join(lines) + "\n"


HEXAGONAL = (90, 90, 120)
CUBIC = (90, 90, 90)
THIRD, TWO_THIRDS = "0.333333333", "0.666666667"
CIFS = {
    # Structures the round robin supplied: Ishizawa et al. (1980), Wyckoff, Zigan & Rothbauer (1967).
    "corundum": cif("corundum", "R -3 c", (4.7592, 4.7592, 12.992, *HEXAGONAL),
                    [("Al", "Al", 0, 0, 0.35228, 0.32), ("O", "O", 0.3064, 0, 0.25, 0.33)]),
    "fluorite": cif("fluorite", "F m -3 m", (5.4649, 5.4649, 5.4649, *CUBIC),
                    [("Ca", "Ca", 0, 0, 0, 0.41), ("F", "F", 0.25, 0.25, 0.25, 0.62)]),
    "zincite": cif("zincite", "P 63 m c", (3.2501, 3.2501, 5.2071, *HEXAGONAL),
                   [("Zn", "Zn", THIRD, TWO_THIRDS, 0.5, 0.454), ("O", "O", THIRD, TWO_THIRDS, 0.88015, 0.732)]),
    "brucite": cif("brucite", "P -3 m 1", (3.147, 3.147, 4.769, *HEXAGONAL),
                   [("Mg", "Mg", 0, 0, 0, 0.5), ("O", "O", THIRD, TWO_THIRDS, 0.2216, 1.0),
                    ("H", "H", THIRD, TWO_THIRDS, 0.43, 1.0)]),
    "ceria": cif("ceria", "F m -3 m", (5.411, 5.411, 5.411, *CUBIC),
                 [("Ce", "Ce", 0, 0, 0, 0.8), ("O", "O", 0.25, 0.25, 0.25, 0.8)]),
    # Ruh & Corfield (1970) J. Am. Ceram. Soc. 53, 126, from COD 9013470.
    "hafnia": cif("hafnia", "P 1 21/c 1", (5.1156, 5.1722, 5.2948, 90, 99.18, 90),
                  [("Hf", "Hf", 0.2759, 0.0412, 0.2078, 0.8), ("O1", "O", 0.073, 0.346, 0.332, 0.8),
                   ("O2", "O", 0.446, 0.748, 0.488, 0.8)]),
    # Salamakha et al. (2001) J. Alloys Compd. 316, 4, from COD 1511491.
    "ndb4": cif("ndb4", "P 4/m b m", (7.1775, 7.1775, 4.0996, 90, 90, 90),
                [("Nd1", "Nd", 0.18306, 0.68306, 0, 0.24), ("B1", "B", 0, 0, 0.2053, 0.24),
                 ("B2", "B", 0.0392, 0.1749, 0.5, 0.24), ("B3", "B", 0.5886, 0.0886, 0.5, 0.24)]),
    "ndb6": cif("ndb6", "P m -3 m", (4.1269, 4.1269, 4.1269, *CUBIC), [("Nd1", "Nd", 0, 0, 0, 0.24), ("B1", "B", 0.1989, 0.5, 0.5, 0.24)]),
}
# Cu Kα: Mendenhall et al. (2017) J. Phys. B 50, 115004, Table IV.
COPPER = [(1.5405925, 3.91, 4.36e-4), (1.5410769, 0.474, 5.58e-4), (1.5443873, 1.53, 4.87e-4), (1.5446782, 0.754, 6.30e-4)]
GRAPHITE = 0.5557
WIDTHS = ["pattern/W", "pattern/X", "pattern/Y"]
GAUSS = ["pattern/U", "pattern/V"]


def toml(data, phases, lines, polarization, stages, *, axial=None, radius=None, background=8, span=(0, 180),
         weighting=None, specimen="", parameters=""):
    text = f'[data]\nfile = "{data}"\nsampling = "point"\nmin = {span[0]}\nmax = {span[1]}\n'
    text += f'weighting = "{weighting}"\n' if weighting else ""
    text += f"[instrument]\npolarization = {polarization}\n"
    text += f"axial = [{axial}, {axial}]\n" if axial else ""
    text += f"radius_mm = {radius}\n" if radius else ""
    for wavelength, weight, width in lines:
        text += f"[[instrument.line]]\nwavelength = {wavelength}\nweight = {weight}\nwidth = {width}\n"
    text += specimen + f"[model]\nbackground_terms = {background}\nmax_iterations = 200\n"
    for name, extra in phases:
        text += f'[[phase]]\nname = "{name}"\ncif = "{name}.cif"\n{extra}'
    for free in stages:
        text += "[[stage]]\nfree = [" + ", ".join(f'"{name}"' for name in free) + "]\n"
    text += "[parameters]\n" + parameters
    return text + ('"pattern/H_L" = { tie = "pattern/S_L" }\n' if axial else "")


class Fit:
    def __init__(self, text, seconds, code):
        self.text, self.seconds, self.code = text, seconds, code
        last = text.split("== stage")[-1]
        found = re.findall(r"^(\S+) +(\S+)  esd (\S+)$", last, re.M)
        self.value = {name: float(value) for name, value, _ in found}
        self.esd = {name: float(esd) if esd != "-" else math.nan for name, _, esd in found}
        self.fraction = {name: float(value) for name, value in re.findall(r"^weight fraction (\S+) +(\S+)%", last, re.M)}
        self.brindley = {name: float(value) for name, value in re.findall(r"^weight fraction (\S+) .*Brindley factor (\S+)$", last, re.M)}
        self.rwp = float((re.findall(r"Rwp (\S+)%", last) or ["nan"])[0])
        self.chi2 = float((re.findall(r"^Rp .*  chi2 (\S+)", last, re.M) or ["nan"])[0])
        self.rexp = float((re.findall(r"Rexp (\S+)%", last) or ["nan"])[0])
        self.points = int((re.findall(r"\((\d+) points", last) or [0])[0])
        # R(F²), wR(F²) and R(F) of a list.
        shares = re.findall(r"^list .*?: R\(F²\) (\S+)%  wR\(F²\) (\S+)%  R\(F\) (\S+)%$", last, re.M)
        self.list = [float(share) / 100 for share in (shares or [("nan",) * 3])[0]]

    def summary(self):
        return f"exit {self.code}, Rwp {self.rwp:.2f} %, Rexp {self.rexp:.2f} %, {self.seconds:.0f} s"


def counts(path, width=8):
    """The fixed-width count fields of a GSAS CONST STD file."""
    header, *lines = pathlib.Path(path).read_text().splitlines()[1:]
    fields = header.split()
    points, start, step = int(fields[2]), float(fields[5]) / 100, float(fields[6]) / 100
    values = [float(line[k:k + width]) for line in lines for k in range(0, 10 * width, width) if line[k:k + width].strip()]
    assert len(values) >= points and all(value == round(value) for value in values), "not raw counts"
    return [(start + i * step, value) for i, value in enumerate(values[:points])]


def counters(path):
    """Fields of the number of counters and their mean count, the esd being √(mean / number)."""
    _, header, *lines = pathlib.Path(path).read_text().splitlines()
    points, start, step = int(header.split()[2]), 10.0, 0.05
    fields = [line[k:k + 8] for line in lines for k in range(0, 80, 8) if line[k:k + 8].strip()]
    assert len(fields) >= points
    rows = [(int(field[:2]), float(field[2:])) for field in fields[:points]]
    return [(start + i * step, mean, math.sqrt(mean / number)) for i, (number, mean) in enumerate(rows)]


def columns(path):
    """Angle, intensity and esd (none in some files) after any header."""
    rows = []
    for line in pathlib.Path(path).read_text().splitlines():
        try:
            rows.append(tuple(map(float, line.split())))
        except ValueError:
            rows.clear()
    return [row for row in rows if len(row) in (2, 3)]


def centidegrees(path):
    return [(two_theta / 100, *rest) for two_theta, *rest in columns(path)]


class Run:
    def __init__(self, source, work):
        self.source, self.work, self.failed, self.jobs, self.checks = source, work, False, {}, []
        for name, text in CIFS.items():
            (work / f"{name}.cif").write_text(text)

    def data(self, name, rows):
        path = self.work / f"{name}.xy"
        path.write_text("".join(" ".join(f"{value:.9g}" for value in row) + "\n" for row in rows))
        return path

    def fit(self, name, text):
        """A function instead of a text gets the fits that had one."""
        self.jobs[name] = text

    def refine(self):
        program = ROOT / "target/release/braggfit"

        def one(item):
            name, text = item
            path = self.work / f"{name}.toml"
            path.write_text(text)
            start = time.monotonic()
            done = subprocess.run([program, "rietveld", path, "--calc", path.with_suffix(".calc")], capture_output=True, text=True)
            path.with_suffix(".log").write_text(done.stdout + done.stderr)
            return name, Fit(done.stdout + done.stderr, time.monotonic() - start, done.returncode)

        # Each refinement has up to 8 threads and keeps two to four of them busy.
        with ThreadPoolExecutor(max(1, os.cpu_count() // 4)) as pool:
            self.fits = dict(pool.map(one, ((name, text) for name, text in self.jobs.items() if not callable(text))))
            later = [(name, text(self.fits)) for name, text in self.jobs.items() if callable(text)]
            self.fits.update(pool.map(one, later))

    def check(self, good, text):
        self.failed |= not good
        print(f"  {'pass' if good else 'FAIL'}  {text}")

    def within(self, fit, name, low, high, factor=1.0, unit=""):
        value = fit.value.get(name, math.nan) * factor
        esd = fit.esd.get(name, math.nan) * factor
        self.check(low <= value <= high, f"{name:<16} {value:10.5f} esd {esd:.5f}, allowed {low:.5f} to {high:.5f} {unit}")

    def converged(self, name):
        fit = self.fits[name]
        print(f"{name}: {fit.summary()}")
        self.check(fit.code == 0, "converged")
        for line in dict.fromkeys(re.findall(r"^(?:warning|at bound|unresolved).*", fit.text.split("== stage")[-1], re.M)):
            print(f"        {line}")
        return fit


# Table 7: range, weighted mean and its esd.
HILL = {
    "a": (8.4764, 8.4859, 8.4804, 0.0004), "b": (5.3962, 5.4024, 5.3989, 0.0003), "c": (6.9568, 6.9650, 6.9605, 0.0004),
    "Pb/x": (0.1875, 0.1883, 0.18783, 0.00004), "Pb/z": (0.1669, 0.1683, 0.16752, 0.00009),
    "S/x": (0.0621, 0.0673, 0.0642, 0.0002), "S/z": (0.6799, 0.6860, 0.6838, 0.0004),
    "O1/x": (0.902, 0.924, 0.9083, 0.0013), "O1/z": (0.585, 0.601, 0.5945, 0.0007),
    "O2/x": (0.177, 0.200, 0.1850, 0.0011), "O2/z": (0.523, 0.548, 0.5398, 0.0013),
    "O3/x": (0.071, 0.080, 0.0778, 0.0005), "O3/y": (0.018, 0.041, 0.0262, 0.0013), "O3/z": (0.806, 0.819, 0.8139, 0.0007),
    "Pb/uiso": (0.90, 2.39, 1.42, 0.11), "S/uiso": (0.29, 1.37, 0.98, 0.08), "O1/uiso": (0.50, 4.2, 1.24, 0.10),
    "O2/uiso": (0.1, 5.8, 1.31, 0.13), "O3/uiso": (0.8, 4.6, 1.27, 0.11),
}
HILL_NEUTRON = {
    "a": (8.4646, 8.4723, 8.4667, 0.0006), "b": (5.3879, 5.3930, 5.3889, 0.0002), "c": (6.9466, 6.9530, 6.9477, 0.0012),
    "Pb/x": (0.1874, 0.1881, 0.18773, 0.00005), "Pb/z": (0.1670, 0.1677, 0.16731, 0.00005),
    "S/x": (0.0638, 0.0666, 0.06490, 0.00017), "S/z": (0.6804, 0.6866, 0.68443, 0.00028),
    "O1/x": (0.9069, 0.9093, 0.90857, 0.00014), "O1/z": (0.5946, 0.5958, 0.59535, 0.00007),
    "O2/x": (0.1930, 0.1947, 0.19366, 0.00012), "O2/z": (0.5425, 0.5438, 0.54329, 0.00008),
    "O3/x": (0.0806, 0.0812, 0.08084, 0.00004), "O3/y": (0.0264, 0.0272, 0.02701, 0.00005), "O3/z": (0.8080, 0.8092, 0.80852, 0.00008),
    "Pb/uiso": (1.18, 1.78, 1.59, 0.03), "S/uiso": (0.36, 0.97, 0.67, 0.04), "O1/uiso": (1.80, 2.33, 2.11, 0.03),
    "O2/uiso": (1.30, 2.05, 1.67, 0.03), "O3/uiso": (1.31, 1.70, 1.55, 0.03),
}


def pbso4_neutrons(run, xray, lines):
    """The neutron pattern alone and with the X-ray one."""
    cwn = run.data("pbso4-cwn", counters(run.source / "pbso4-hill-round-robin/PBSO4.CWN"))

    def pattern(prefix, data, instrument):
        return (f'[{prefix}data]\nfile = "{data}"\nsampling = "point"\n[{prefix}instrument]\naxial = [0.02, 0.02]\n'
                + instrument.replace("[[", f"[[{prefix}"))

    def rest(own, positions, phase, parameters, tensors=True):
        cells = [f"{own}PbSO4/{axis}" for axis in "abc"]
        u = [f"PbSO4/*/u{ij}" for ij in ("11", "22", "33", "12", "13", "23")] if tensors else ["PbSO4/*/uiso"]
        stages = [["*PbSO4/scale", "*/background/*"], ["*/W", *cells, *positions],
                  ["*/U", "*/V", "*/X", "*/Y", *(f"PbSO4/*/{x}" for x in "xyz")], ["*/S_L", *u]]
        text = "[model]\nbackground_terms = 10\nmax_iterations = 200\n"
        text += f'[[phase]]\nname = "PbSO4"\ncif = "PbSO4.cif"\n{phase}' + 'anisotropic = ["*"]\n' * tensors
        text += "".join("[[stage]]\nfree = [" + ", ".join(f'"{name}"' for name in free) + "]\n" for free in stages)
        return text + "[parameters]\n" + parameters

    neutron = 'radiation = "neutron"\nwavelength = 1.909\n'
    copper = f"polarization = {GRAPHITE}\nradius_mm = 173.0\n"
    copper += "".join(f"[[instrument.line]]\nwavelength = {w}\nweight = {i}\n" for w, i, _ in lines)
    start = '"{0}/H_L" = {{ tie = "{0}/S_L" }}\n"{0}/W" = {{ value = {1} }}\n'
    for name, tensors in [("pbso4-neutron", True), ("pbso4-neutron-isotropic", False)]:
        run.fit(name, pattern("", cwn, neutron) + rest("", ["pattern/zero"], "", start.format("pattern", 0.2), tensors))
    both = '[[pattern]]\nname = "xray"\n' + pattern("pattern.", xray, copper).replace("[pattern.instrument]", 'weighting = "sqrt"\n[pattern.instrument]', 1)
    both += '[[pattern]]\nname = "neutron"\n' + pattern("pattern.", cwn, neutron)
    cells = [f"PbSO4/{axis}" for axis in "abc"]
    run.fit("pbso4-both", both + rest("neutron/", ["xray/displacement", "neutron/zero", *cells], 'anomalous = "table"\n',
                                      start.format("xray", 0.01) + start.format("neutron", 0.2)))


def judge_neutrons(run):
    alone, both = run.converged("pbso4-neutron"), run.converged("pbso4-both")
    print(f"  pbso4-neutron-isotropic: {run.fits['pbso4-neutron-isotropic'].summary()}")
    for line in re.findall(r"^pattern \S+: Rp.*", both.text.split("== stage")[-1], re.M):
        print(f"        {line}")

    def value(fit, name, key):
        if key.endswith("uiso"):
            atom = key.split("/")[0]
            return 8 * math.pi**2 * float(re.findall(rf"^  {atom} .* uiso (\S+)", fit.text, re.M)[0])
        value = fit.value.get(name, math.nan)
        return value + (key == "O1/x" and value < 0)

    def show(good, title, key, found, low, high, mean, sigma):
        run.check(good, f"{title:<8} {key.replace('uiso', 'B'):<5} {found:9.5f}  range {low} to {high}  mean {mean}({sigma})  {(found - mean) / sigma:+6.1f} esd of the mean")

    for key, (low, high, mean, sigma) in HILL_NEUTRON.items():
        found = value(alone, f"PbSO4/{key}", key)
        show(low <= found <= high, "neutrons", key, found, low, high, mean, sigma)
    for key, (low, high, mean, sigma) in HILL_NEUTRON.items():
        found = value(both, f"PbSO4/{key}", key)
        if len(key) == 1:
            show(HILL[key][0] <= found <= HILL[key][1], "X-rays", key, found, *HILL[key])
            found = value(both, f"neutron/PbSO4/{key}", key)
        elif not key.startswith("O") or key.endswith("uiso"):
            low, high = min(low, HILL[key][0]), max(high, HILL[key][1])
        show(low <= found <= high, "both", key, found, low, high, mean, sigma)


RESTRAINTS = "".join(f'[[restraint]]\ndistance = ["S", "{oxygen}"]\ntarget = 1.473\nsigma = 0.01\n' for oxygen in ("O1", "O2", "O3"))


def judge_restraints(run):
    free, held = run.fits["pbso4-with"], run.converged("pbso4-restrained")
    print(f"  without: {free.summary()}")

    def place(fit, atom):
        x, y, z = (fit.value.get(f"PbSO4/{atom}/{axis}", 0.25 if axis == "y" else math.nan) for axis in "xyz")
        return [x - round(x), y, z]

    def lengths(fit, difference):
        return [d * fit.value.get(f"PbSO4/{axis}", math.nan) for d, axis in zip(difference, "abc")]

    def off(fit):
        parts = []
        for atom in ("O1", "O2", "O3"):
            truth = [HILL_NEUTRON.get(f"{atom}/{axis}", (0, 0, 0.25))[2] for axis in "xyz"]
            difference = [found - true for found, true in zip(place(fit, atom), truth)]
            difference[0] -= round(difference[0])
            moved = lengths(fit, difference)
            parts += moved if atom == "O3" else moved[::2]
        return math.sqrt(sum(d * d for d in parts) / len(parts))

    for atom in ("O1", "O2", "O3"):
        found, before = (math.hypot(*lengths(fit, [o - s for o, s in zip(place(fit, atom), place(fit, "S"))])) for fit in (held, free))
        run.check(abs(found - 1.473) <= 0.03, f"S-{atom} {found:.4f} Å, allowed 1.443 to 1.503;  without {before:.4f}")
    run.check(off(held) < off(free), f"oxygen {off(held):.4f} Å from the neutron positions, without {off(free):.4f}")
    outside = []
    for key, (low, high, *_) in HILL.items():
        value = held.value.get(f"PbSO4/{key}", math.nan) + (key == "O1/x" and held.value.get("PbSO4/O1/x", 0) < 0)
        if key[-1] in "xyz" and not low <= value <= high:
            outside.append(f"{key} {value:.5f}")
    run.check(not outside, f"coordinates within the X-ray range {' '.join(outside)}")
    run.check(held.rwp <= free.rwp + 0.1, f"Rwp {held.rwp:.2f} %, allowed {free.rwp + 0.1:.2f}")


def pbso4(run):
    source = run.source / "pbso4-hill-round-robin"
    data = run.data("pbso4", counts(source / "PBSO4.XRA"))
    (run.work / "PbSO4.cif").write_text((source / "PbSO4-Wyckoff.cif").read_text())
    stages = [["PbSO4/scale", "pattern/background/*"], WIDTHS, ["PbSO4/a", "PbSO4/b", "PbSO4/c", "pattern/displacement"],
              ["PbSO4/*/uiso"], ["PbSO4/*/x", "PbSO4/*/y", "PbSO4/*/z"], GAUSS, ["pattern/S_L"]]
    # The wavelengths the round robin gave out; other ones change the cell.
    lines = [(1.5405, 1.0, 0.0), (1.5443, 0.5, 0.0)]
    for name, anomalous in [("pbso4-with", 'anomalous = "table"\n'), ("pbso4-without", "")]:
        run.fit(name, toml(data, [("PbSO4", anomalous)], lines, GRAPHITE, stages, axial=0.02, radius=173.0,
                           background=10, weighting="sqrt"))
    run.fit("pbso4-restrained", run.jobs["pbso4-with"] + RESTRAINTS)
    pbso4_neutrons(run, data, lines)
    yield
    judge_neutrons(run)
    judge_restraints(run)
    fits = [run.converged("pbso4-with"), run.fits["pbso4-without"]]
    print(f"  pbso4-without: {fits[1].summary()}")
    for key, (low, high, mean, sigma) in HILL.items():
        factor = 8 * math.pi**2 if key.endswith("uiso") else 1.0
        values = [fit.value.get(f"PbSO4/{key}", math.nan) * factor + (key == "O1/x" and fit.value.get("PbSO4/O1/x", 0) < 0) for fit in fits]
        name = key.replace("uiso", "B")
        run.check(low <= values[0] <= high, f"{name:<5} {values[0]:9.5f}  range {low} to {high}  mean {mean}({sigma})  "
                  f"{(values[0] - mean) / sigma:+6.1f} esd of the mean;  without f′, f″ {values[1]:9.5f}")


def lab6(run):
    data = run.data("lab6", centidegrees(run.source / "11bm-fitpeaks/11bmb_3844.fxye"))
    (run.work / "LaB6.cif").write_text((ROOT / "examples/LaB6.cif").read_text())
    stages = [["LaB6/scale", "pattern/background/*"], ["LaB6/a", "pattern/zero"], WIDTHS,
              ["LaB6/La/uiso", "LaB6/B/uiso", "LaB6/B/x"], GAUSS, ["pattern/S_L"]]
    start = '"pattern/W" = { value = 1e-5 }\n"pattern/X" = { value = 1e-3 }\n"pattern/Y" = { value = 1e-3 }\n'
    run.fit("lab6", toml(data, [("LaB6", 'anomalous = "table"\n')], [(0.413128, 1.0, 0.0)], 0.99, stages, axial=0.0011,
                         background=10, span=(4, 60), parameters=start))
    yield
    fit = run.converged("lab6")
    run.within(fit, "LaB6/a", 4.1569162 * (1 - 5e-5), 4.1569162 * (1 + 5e-5), 1.0, "Å")
    print(f"        {(fit.value.get('LaB6/a', math.nan) / 4.1569162 - 1) * 1e6:+.1f} ppm from the certificate")
    run.within(fit, "LaB6/B/x", 0.1978, 0.2008)


def atoms(path):
    """Label, element, coordinates of the site loop of a tutorial CIF."""
    sites = re.findall(r"^(\w+) +([A-Z][a-z]?)[\d+-]* +([-\d.]+) +([-\d.]+) +([-\d.]+) +[\d.]+ +U\w+ +([\d.]+) +\d+", path.read_text(), re.M)
    return [(label, element, *map(float, xyz), float(u) * 8 * math.pi**2) for label, element, *xyz, u in sites]


def weights(fit, contents):
    """Weight fractions from scale × V² × density, as |F|² is that of the whole cell and the scale takes 1/V²."""
    parts = {}
    for phase, (atoms_in_cell, volume) in contents.items():
        cell = [fit.value.get(f"{phase}/{axis}", math.nan) for axis in "ac"]
        mass = sum(MASS[element] * number for element, number in atoms_in_cell.items())
        parts[phase] = fit.value.get(f"{phase}/scale", math.nan) * mass * volume(*cell)
    return {phase: 100 * part / sum(parts.values()) for phase, part in parts.items()}


def cubed(a, _):
    return a**3


def hexagonal(a, c):
    return math.sqrt(0.75) * a * a * c


def nac(run):
    source = run.source / "nac-11bm"
    data = run.data("nac", centidegrees(source / "11BM_NAC.fxye"))
    sites = atoms(source / "NAC.cif")
    (run.work / "NAC.cif").write_text(cif("NAC", "I 21 3", (10.251218,) * 3 + CUBIC, sites))
    stages = [["*/scale", "pattern/background/*"], ["NAC/a", "fluorite/a", "pattern/zero"], WIDTHS,
              ["NAC/*/uiso", "fluorite/*/uiso"], ["NAC/*/x", "NAC/*/y", "NAC/*/z"], GAUSS, ["pattern/S_L"]]
    start = '"pattern/W" = { value = 1e-5 }\n"pattern/X" = { value = 1e-3 }\n"pattern/Y" = { value = 1e-3 }\n'
    for name, tensors in [("nac", 'anisotropic = ["*"]\n'), ("nac-isotropic", "")]:
        free = [[key.replace("NAC/*/uiso", "NAC/*/u*") for key in stage] for stage in stages]
        run.fit(name, toml(data, [("NAC", 'anomalous = "table"\n' + tensors), ("fluorite", 'anomalous = "table"\n')],
                           [(0.413909, 1.0, 0.0)], 0.99, free, axial=0.0011, background=12, span=(3, 40), parameters=start))
    yield
    isotropic = run.converged("nac-isotropic")
    for label, _, *xyz, _ in sites:
        for axis, value in zip("xyz", xyz):
            if abs(isotropic.value.get(f"NAC/{label}/{axis}", value) - value) > 0.002:
                print(f"        beyond ± 0.002: {label}/{axis} {isotropic.value[f'NAC/{label}/{axis}']:.5f}, reference {value}")
    fit = run.converged("nac")
    run.within(fit, "NAC/a", 10.251218 * (1 - 5e-5), 10.251218 * (1 + 5e-5), 1.0, "Å")
    for label, _, *xyz, _ in sites:
        for axis, value in zip("xyz", xyz):
            if f"NAC/{label}/{axis}" in fit.value:
                run.within(fit, f"NAC/{label}/{axis}", value - 0.002, value + 0.002)
    share = weights(fit, {"NAC": ({"Na": 8, "Ca": 12, "Al": 8, "F": 56}, cubed), "fluorite": ({"Ca": 4, "F": 8}, cubed)})
    print(f"        CaF2 {share['fluorite']:.1f} wt%")
    run.check(max(abs(share[phase] - fit.fraction[phase]) for phase in share) < 0.01, "the program's weight fractions agree with ours")


# Uiso (Å²) put into the capillary patterns and taken out of the result: without it the refined ones
# end at their limit, zero, and show no trend.
ADDED = {"ceria": 0.01, "hafnia": 0.03}


def capillary(run):
    source = run.source / "absorption-mud-zenodo16900908/data"
    # Kα1 and Kα2 of molybdenum, weighted mean 0.71075 Å; the Göbel mirror passes both.
    lines = [(0.709317, 1.0, 0.0), (0.713607, 0.5, 0.0)]
    raw = "CeO2_635um_accum_0_pcorr.xy"
    cases = [("ceria-0", "ceria", raw, 0.0), ("ceria-0.969", "ceria", raw, 0.969), ("ceria-1.527", "ceria", raw, 1.527),
             ("ceria-theirs-0.969", "ceria", "CeO2_635um_accum_0_corrected_muD_1_938_pcorr.xy", 0.0),
             ("ceria-theirs-1.527", "ceria", "CeO2_635um_accum_0_corrected_muD_3_054_pcorr.xy", 0.0),
             ("hafnia-0", "hafnia", "HfO2_635um_acum_0.xy", 0.0), ("hafnia-4.084", "hafnia", "HfO2_635um_acum_0.xy", 4.084)]
    for name, phase, file, mu_r in cases:
        # In place of an unknown count scale: gives a reduced χ² near one.
        unit = 0.1 if phase == "ceria" else 0.03
        # The esds of the uncorrected file, carried through the correction, so that ours and theirs weigh alike.
        first = columns(source / (raw if phase == "ceria" else file))
        rows = []
        for (x, y), (_, before) in zip(columns(source / file), first, strict=True):
            damping = math.exp(-((4 * math.pi * math.sin(math.radians(x / 2)) / 0.71075) ** 2) * ADDED[phase])
            rows.append((x, y * damping, unit * math.sqrt(max(before, 1.0)) * (y / before if before > 0 else 1.0) * damping))
        data = run.data(name, rows)
        cell = ["ceria/a"] if phase == "ceria" else [f"hafnia/{key}" for key in ("a", "b", "c", "beta")]
        metal, anions = ("Ce", ["ceria/O/uiso"]) if phase == "ceria" else ("Hf", ["hafnia/O1/uiso"])
        # The ceria lines are too broad for a cell from the starting widths.
        shape = [WIDTHS, [*cell, "pattern/zero"]] if phase == "ceria" else [[*cell, "pattern/zero", *WIDTHS]]
        stages = [[f"{phase}/scale", "pattern/background/*"], *shape, [f"{phase}/{metal}/uiso", *anions], GAUSS]
        run.fit(name, toml(data, [(phase, 'anomalous = "table"\n')], lines, '"corrected"' if phase == "ceria" else 0.5, stages, background=16,
                           span=(8, 138) if phase == "ceria" else (8, 90), specimen=f"[specimen.capillary]\nmu_r = {mu_r}\n",
                           parameters='"hafnia/O2/uiso" = { tie = "hafnia/O1/uiso" }\n' if phase == "hafnia" else ""))
    yield
    fits = {name: run.converged(name) for name, *_ in cases}
    uiso = {name: fit.value.get(("ceria/Ce" if "ceria" in name else "hafnia/Hf") + "/uiso", math.nan) - ADDED[name.split("-")[0]] for name, fit in fits.items()}
    for name, value in uiso.items():
        print(f"        {name:<20} Uiso of the metal {value:+.5f}")
    run.check(uiso["ceria-0"] < uiso["ceria-0.969"] < uiso["ceria-1.527"], "Uiso(Ce) rises with μR")
    run.check(uiso["hafnia-0"] < uiso["hafnia-4.084"], "Uiso(Hf) rises with μR")
    for mu_r in ("0.969", "1.527"):
        ours, theirs, effect = uiso[f"ceria-{mu_r}"], uiso[f"ceria-theirs-{mu_r}"], uiso[f"ceria-{mu_r}"] - uiso["ceria-0"]
        run.check(abs(ours - theirs) <= 0.05 * abs(effect), f"μR {mu_r}: Uiso(Ce) {ours:.5f}, from their corrected file {theirs:.5f}, effect {effect:.5f}")
    uncorrected = columns(source / raw)
    for file, mu_r in [("corrected_muD_1_938", 0.969), ("corrected_muD_3_054", 1.527), ("muD_10", 5.0)]:
        corrected = columns(source / f"CeO2_635um_accum_0_{file}_pcorr.xy")
        table = cylinder(mu_r, [uncorrected[i][0] for i in range(0, 5631, 70)])
        ratios = [(corrected[i][1] / uncorrected[i][1] * a, uncorrected[i][0]) for i, a in zip(range(0, 5631, 70), table)]
        low, high = min(ratios), max(ratios)
        run.check(low[0] >= 0.98 and high[0] <= 1.02, f"μR {mu_r}: their correction / ours {low[0]:.4f} at {low[1]:.0f}° to {high[0]:.4f} at {high[1]:.0f}°")


def cylinder(mu_r, angles):
    """Our transmission of a capillary."""
    done = subprocess.run([ROOT / "target/release/examples/transmission", str(mu_r)], input="\n".join(map(str, angles)), capture_output=True, text=True, check=True)
    return [float(line) for line in done.stdout.split()]


WEIGHED = {"corundum": (21.27, 19.80, 22.20), "fluorite": (22.53, 21.40, 23.70), "zincite": (19.94, 18.40, 20.60), "brucite": (36.26, 35.70, 38.30)}
CONTENTS = {"corundum": ({"Al": 12, "O": 18}, hexagonal), "fluorite": ({"Ca": 4, "F": 8}, cubed),
            "zincite": ({"Zn": 2, "O": 2}, hexagonal), "brucite": ({"Mg": 1, "O": 2, "H": 2}, hexagonal)}


PARTICLES = {"corundum": 28.0, "fluorite": 3.6, "zincite": 1.4, "brucite": 2.9}


def cpd(run):
    rows = columns(run.source / "cpd-qpa-round-robin/data/cpd-2.prn")
    assert all(count == round(count) for _, count in rows), "not raw counts"
    data = run.data("cpd", rows)
    stages = [["*/scale", "pattern/background/*"], ["*/a", "corundum/c", "zincite/c", "brucite/c", "pattern/displacement", *WIDTHS], GAUSS, ["pattern/S_L"]]
    march = "march = { direction = [0, 0, 1], r = 0.8 }\n"
    for name, texture, own in [("cpd", march, True), ("cpd-one-shape", march, False), ("cpd-untextured", "", False)]:
        phases = [(phase, f'anomalous = "table"\nparticle_um = {PARTICLES[phase]}\n' + (texture if phase == "brucite" else "") +
                   ('own_widths = true\n' if own and phase != "corundum" else "")) for phase in WEIGHED]
        last = ([["brucite/march"]] if texture else []) + ([[f"{phase}/{key}" for phase in list(WEIGHED)[1:] for key in "XY"]] if own else [])
        run.fit(name, toml(data, phases, COPPER, GRAPHITE, stages + last, axial=0.02, radius=173.0, background=12, span=(10, 148),
                           weighting="sqrt", specimen="[specimen.plate]\n"))
    yield
    off = {}
    for name in ("cpd-untextured", "cpd-one-shape", "cpd"):
        fit = run.converged(name)
        share = weights(fit, CONTENTS)
        off[name] = sum(abs(share[phase] - weighed) for phase, (weighed, _, _) in WEIGHED.items())
        for what, values in [("without Brindley", share), ("with Brindley", fit.fraction)]:
            for phase, (weighed, low, high) in WEIGHED.items():
                good = low <= values.get(phase, math.nan) <= high
                text = f"{phase:<9} {values.get(phase, math.nan):6.2f} wt% {what}, weighed {weighed}, better half of the participants {low} to {high}"
                if name == "cpd":
                    run.check(good, text)
                else:
                    print(f"        {text}{'' if good else ', beyond'}")
        # The correction divides the mass by the factor.
        masses = {phase: fit.fraction.get(phase, math.nan) * fit.brindley.get(phase, math.nan) for phase in share}
        far = max(abs(share[phase] - 100 * mass / sum(masses.values())) for phase, mass in masses.items())
        run.check(far < 0.03, f"the program's weight fractions, their correction taken off, agree with ours: {far:.3f} wt%")
        if name != "cpd-untextured":
            print(f"        March r {fit.value.get('brucite/march', math.nan):.4f} esd {fit.esd.get('brucite/march', math.nan):.4f}")
    run.check(off["cpd-one-shape"] < off["cpd-untextured"], f"sum of the deviations {off['cpd-one-shape']:.2f} wt% with March-Dollase, {off['cpd-untextured']:.2f} without")
    run.check(run.fits["cpd-one-shape"].rwp < run.fits["cpd-untextured"].rwp, "Rwp is lower with March-Dollase")
    run.check(run.fits["cpd"].rwp < run.fits["cpd-one-shape"].rwp, "Rwp is lower with widths for each phase")


def ceo2(run):
    source = run.source / "ceo2-size-strain-round-robin/data"
    sharp, broad = (run.data(f"ceo2-{name}", columns(source / f"steph{name}.xy")) for name in ("sh", "br"))
    line, table = [(0.6998, 1.0, 0.0)], 'anomalous = "table"\n'
    first = [["ceria/scale", "pattern/background/*"], ["ceria/a", "pattern/zero"]]
    uiso = ["ceria/Ce/uiso", "ceria/O/uiso"]
    start = '"pattern/W" = { value = 1e-5 }\n"pattern/X" = { value = 3e-3 }\n"pattern/Y" = { value = 5e-3 }\n'
    plate, rough = "[specimen.plate]\nroughness = [0.5, 0.1]\n", ["pattern/roughness_p", "pattern/roughness_q"]
    for name, axial in [("ceo2-annealed", 0.005), ("ceo2-annealed-symmetric", None)]:
        stages = [*first, WIDTHS, uiso, GAUSS] + ([["pattern/S_L"]] if axial else [])
        run.fit(name, toml(sharp, [("ceria", table)], line, 1.0, [*stages, rough], axial=axial,
                           background=3, span=(12, 60), specimen=plate, parameters=start))

    def broadened(mixing):
        def text(fits):
            instrument = fits["ceo2-annealed"].value
            fixed = [f'"pattern/{key}" = {{ value = {instrument.get(f"pattern/{key}", math.nan)} }}\n' for key in ("U", "V", "W", "X", "Y", "S_L")]
            # The same strain in every direction.
            fixed.append('"ceria/s220" = { tie = "2 * {ceria/s400}" }\n')
            terms = f"size = {{ diameter = 200, mixing = 0.5 }}\nstrain = {{ start = 2e-4, mixing = {mixing} }}\n"
            return toml(broad, [("ceria", table + terms)], line, 1.0, [*first, ["ceria/size_*"], [*uiso, "ceria/s400"], rough], axial=0.005,
                        background=3, span=(10, 79.2), specimen=plate, parameters="".join(fixed))
        return text
    run.fit("ceo2", broadened(1))
    run.fit("ceo2-gaussian-strain", broadened(0))
    yield
    annealed = run.converged("ceo2-annealed")
    print(f"        chi2 {annealed.chi2:.2f}, without asymmetry {run.fits['ceo2-annealed-symmetric'].chi2:.2f}")
    # Integral breadth over FWHM.
    lorentzian, gaussian = math.pi / 2, math.sqrt(math.pi / math.log(2)) / 2

    def published(fit, shape):
        """Size, ratio and strain as in equations 9, 10 and 18 of the paper."""
        value = lambda name: fit.value.get(f"ceria/{name}", math.nan)
        breadth, mixing = value("size_0_0") / 1000, value("size_mixing")
        l, g = mixing * breadth, (1 - mixing) * breadth
        k = l / (math.sqrt(math.pi) * g)
        strain = math.sqrt(8 * math.log(2) * value("s400") * 1e-8) * value("a") ** 2 / 2 * shape / 2
        return math.erfc(k) * math.exp(k * k) / g, g / l, strain * 1e4
    size, ratio, strain = published(run.converged("ceo2"), lorentzian)
    run.check(abs(size / 236 - 1) <= 0.05, f"size {size:.1f} Å, published 236, allowed ± 5 %")
    run.check(abs(strain - 2.3) <= 0.5, f"strain {strain:.2f}e-4, published 2.3, allowed ± 0.5")
    run.check(abs(ratio - 0.84) <= 0.05, f"Gaussian to Lorentzian breadth of the size {ratio:.3f}, published 0.84, allowed ± 0.05")
    other = run.fits["ceo2-gaussian-strain"]
    size, ratio, strain = published(other, gaussian)
    print(f"        with a Gaussian strain: size {size:.1f} Å, strain {strain:.2f}e-4, ratio {ratio:.3f}, chi2 {other.chi2:.2f} instead of {run.fits['ceo2'].chi2:.2f}")


def ndb4(run):
    # Angle, difC, Δt/t, shortest d, starting values of sigma1, alpha1, beta0 and beta1.
    banks = {
        "5_6": (152.911, 20752.1, 0.00064, 0.8, (32, 0.056, 0.0046, 0.0049)),
        "4_7": (121.683, 18640.7, 0.00066, 0.8, (63, 0.057, 0.0045, 0.0068)),
        "3_8": (89.9996, 15093.7, 0.00069, 0.8, (113, 0.057, 0.0043, 0.014)),
        "2_9": (58.308, 10398.8, 0.00074, 1.0, (241, 0.064, 0.0039, 0.052)),
    }
    sites = {"Nd1/x": (0.18306, 0.001), "B1/z": (0.2053, 0.003), "B2/x": (0.0392, 0.003), "B2/y": (0.1749, 0.003), "B3/x": (0.5886, 0.003)}

    def model(names):
        joint = len(names) > 1
        own = {name: f"b{name}" if joint else "pattern" for name in names}
        table, text = "pattern." if joint else "", ""
        start = {"ndb4/a": 7.218, "ndb4/c": 4.1, "ndb6/a": 4.125, "ndb4/*/uiso": 0.004}
        for name in names:
            angle, scale, bins, shortest, pulse = banks[name]
            data = run.source / f"ndb4-zenodo11297311/data/48231-{name}raw-0.dat"
            text += f'[[pattern]]\nname = "b{name}"\n' if joint else ""
            text += f'[{table}data]\nfile = "{data}"\nsampling = {{ relative_bin_width = {bins} }}\n'
            text += f'min = {scale * shortest:.0f}\nmax = {scale * 4.5:.0f}\n[{table}instrument]\nradiation = "neutron"\n'
            text += f'[{table}instrument.time_of_flight]\ntwo_theta = {angle}\ndif_c = {scale}\npulse = "back_to_back"\n'
            text += "absorption = { cylinder = { per_angstrom = 0.16 } }\n"
            start.update(zip((f"{own[name]}/{key}" for key in ("sigma1", "alpha1", "beta0", "beta1")), pulse))
        text += "[model]\nbackground_terms = 10\nmax_iterations = 100\n"
        for phase, borons in (("ndb4", ("B1", "B2", "B3")), ("ndb6", ("B1",))):
            lengths = ", ".join(["Nd1 = 7.69", *(f"{boron} = 6.582" for boron in borons)])
            text += f'[[phase]]\nname = "{phase}"\ncif = "{phase}.cif"\nlengths = {{ {lengths} }}\n'
        widths = [f"{prefix}/{key}" for prefix in own.values() for key in ("sigma1", "alpha1", "beta0", "beta1")]
        calibration = [f"{own[name]}/difC" for name in names[1:]]
        for free in (["*/scale", "*/background/*"], ["ndb4/a", "ndb4/c", "ndb6/a", *calibration, *widths],
                     ["ndb4/*/uiso", *(f"ndb4/{site}" for site in sites)]):
            text += "[[stage]]\nfree = [" + ", ".join(f'"{name}"' for name in free) + "]\n"
        return text + "[parameters]\n" + "".join(f'"{name}" = {{ value = {value} }}\n' for name, value in start.items())
    run.fit("ndb4", model(list(banks)))
    for name in banks:
        run.fit(f"ndb4-{name}", model([name]))
    yield
    fit = run.converged("ndb4")
    for site, (published, allowed) in sites.items():
        run.within(fit, f"ndb4/{site}", published - allowed, published + allowed)
    for axis, published in (("a", 7.1775), ("c", 4.0996)):
        run.within(fit, f"ndb4/{axis}", published * 0.995, published * 1.005, 1.0, "Å")
    last = fit.text.split("== stage")[-1]
    for name, rwp in re.findall(r"^pattern (\S+): .*?Rwp (\S+)%", last, re.M):
        run.check(float(rwp) <= 10, f"{name}: Rwp {rwp} %, allowed 10 %")
    for name in banks:
        alone = run.converged(f"ndb4-{name}")
        far = {site: abs(alone.value.get(f"ndb4/{site}", math.nan) - fit.value.get(f"ndb4/{site}", math.nan)) for site in sites}
        run.check(all(value <= 0.003 for value in far.values()),
                  "from the joint fit: " + ", ".join(f"{site} {value:.4f}" for site, value in far.items()) + ", allowed 0.003")


def listed(folder, name, data):
    """The CIF and the rows h k l F²calc F² σ of its reflection file, written as h k l F² σ."""
    text = (folder / f"{name}.cif").read_text()
    rows = [line.split() for line in (folder / f"{name}.hkl").read_text().splitlines()]
    rows = [row for row in rows if len(row) == 7 and row[6] in "o<x" and re.fullmatch(r"-?\d+", row[0])]
    data.write_text("".join(" ".join((*row[:3], *row[4:6])) + "\n" for row in rows))
    return text, rows


def published(text, phase, bound=()):
    """Coordinates and displacements with their esds; what the symmetry fixes has none, and `bound` are
    the endings of those that follow from others."""
    def loop(label):
        block = re.search(rf"^loop_\n((?:_\S+\n)*{label}\n(?:_\S+\n)*)((?:[^_l#].*\n)+)", text, re.M)
        rows = [dict(zip(block[1].split(), row.split())) for row in block[2].splitlines()]
        return {row[label]: row for row in rows}

    values = {}
    for label, row in loop("_atom_site_label").items():
        values |= {f"{phase}/{label}/{axis}": row[f"_atom_site_fract_{axis}"] for axis in "xyz"}
    for label, row in loop("_atom_site_aniso_label").items():
        values |= {f"{phase}/{label}/u{ij}": row[f"_atom_site_aniso_U_{ij}"] for ij in ("11", "22", "33", "12", "13", "23")}
    esds = {name: re.fullmatch(r"(-?\d+\.(\d+))\((\d+)\)", value) for name, value in values.items()}
    return {name: (float(m[1]), int(m[3]) / 10 ** len(m[2])) for name, m in esds.items() if m and not name.endswith(tuple(bound))}


def moved(values):
    """Coordinates 0.01 off and displacements of 0.012 Å², as [parameters]."""
    start = {}
    for i, (name, (value, _)) in enumerate(values.items()):
        kind = name.rsplit("/", 1)[1]
        start[name] = value + 0.01 * (-1) ** i if kind in "xyz" else 0.012 if kind[1] == kind[2] else 0.0
    return "".join(f'"{name}" = {{ value = {value:.5f} }}\n' for name, value in start.items())


def judge_list(run, name, values, expected):
    fit = run.converged(name)
    run.check((len(values), fit.points) == expected, f"{len(values)} values, {fit.points} reflections")
    for own, (value, esd) in values.items():
        run.within(fit, own, value - 3 * esd, value + 3 * esd)
    return fit


def close(run, what, found, stated, apart=0.003):
    run.check(abs(found - stated) <= apart, f"{what} {found:.4f}, published {stated}, allowed {apart} apart")


def feso4(run):
    folder = run.source / "cod-2216658"
    data = run.work / "feso4.hkl"
    text, rows = listed(folder, "2216658", data)
    values = published(text, "feso4")
    run.fit("feso4", f"""
[data]
file = "{data}"
weighting = {{ shelx = {{ a = 0.0237, b = 0.0945 }} }}
[data.intensities]
format = "columns"
[instrument]
wavelength = 0.71073
[[phase]]
name = "feso4"
cif = "{folder / "2216658.cif"}"
anomalous = "table"
[[stage]]
free = ["feso4/scale"]
[[stage]]
free = ["feso4/*/x", "feso4/*/y", "feso4/*/z"]
[[stage]]
free = ["feso4/*/u*"]
[parameters]
""" + moved(values))
    yield
    judge_list(run, "feso4", values, (33, 922))
    found = [tuple(map(float, line.split()[1:3])) for line in (run.work / "feso4.calc").read_text().splitlines()[1:]]
    strong = [(math.sqrt(o), math.sqrt(c)) for (o, c), row in zip(found, rows) if o > 2 * float(row[5])]
    r1 = sum(abs(o - c) for o, c in strong) / sum(o for o, _ in strong)
    close(run, "R1", r1, float(re.search(r"_refine_ls_R_factor_gt +(\S+)", text)[1]), 0.005)


def nacl(run):
    folder = run.source / "sxtal-xray-nacl-cod2108652"
    data, raw = run.work / "nacl.hkl", run.work / "nacl-raw.hkl"
    text, rows = listed(folder, "2108652", data)
    values = published(text, "nacl", ("u22", "u33"))
    lines = []
    for *hkl, calculated, observed, sigma, _ in rows:
        sine = 0.71073 / 2 / 5.6035 * math.hypot(*map(int, hkl))
        lost = (1 + 0.001 * 0.210 * float(calculated) * 0.71073**3 / math.sin(2 * math.asin(sine))) ** -0.5
        lines.append(" ".join((*hkl, f"{lost * float(observed):.4f}", f"{lost * float(sigma):.4f}")) + "\n")
    raw.write_text("".join(lines))
    for name, file, extinction, free in (
        ("nacl", data, "", ""),
        ("nacl-raw", raw, 'extinction = { model = "empirical", start = 0.05 }\n', '[[stage]]\nfree = ["nacl/extinction"]\n'),
    ):
        run.fit(name, f"""
[data]
file = "{file}"
weighting = {{ shelx = {{ a = 0.0467 }} }}
[data.intensities]
format = "columns"
[instrument]
wavelength = 0.71073
[[phase]]
name = "nacl"
cif = "{folder / "2108652.cif"}"
anomalous = "table"
{extinction}[[stage]]
free = ["nacl/scale"]
[[stage]]
free = ["nacl/*/u11"]
{free}[parameters]
""" + moved(values))
    yield
    for name in ("nacl", "nacl-raw"):
        fit = judge_list(run, name, values, (2, 1714))
        close(run, "R(F)", fit.list[2], 0.0152)
        close(run, "wR(F²)", fit.list[1], 0.0347)
    run.within(fit, "nacl/extinction", 0.195, 0.225)


def ba2coge2o7(run):
    folder = run.source / "sxtal-neutron-ba2coge2o7-cod2300614"
    data = run.work / "ba2coge2o7.hkl"
    text, _ = listed(folder, "2300614", data)
    mirror = [f"/{atom}/{own}" for atom in ("Ba", "Co", "Ge", "O1", "O2") for own in ("y", "u22", "u13")]
    values = published(text, "bcgo", mirror)
    lengths = ", ".join(f"{atom} = {b}" for atom, b in
                        {"Ba": 5.070, "Co": 2.490, "Ge": 8.185, "O1": 5.803, "O2": 5.803, "O3": 5.803}.items())
    run.fit("ba2coge2o7", f"""
[data]
file = "{data}"
weighting = {{ shelx = {{ a = 0.02, f = 1.0 }} }}
[data.intensities]
format = "columns"
[instrument]
radiation = "neutron"
wavelength = 0.793
[[phase]]
name = "bcgo"
cif = "{folder / "2300614.cif"}"
lengths = {{ {lengths} }}
[[stage]]
free = ["bcgo/scale"]
[[stage]]
free = ["bcgo/*/x", "bcgo/*/y", "bcgo/*/z"]
[[stage]]
free = ["bcgo/*/u*"]
[parameters]
""" + moved(values))
    yield
    fit = judge_list(run, "ba2coge2o7", values, (33, 552))
    close(run, "R(F)", fit.list[2], 0.0164)
    close(run, "wR(F²)", fit.list[1], 0.0420)


def main():
    sets = {"pbso4": pbso4, "lab6": lab6, "nac": nac, "capillary": capillary, "cpd": cpd, "ceo2": ceo2, "ndb4": ndb4, "feso4": feso4,
            "nacl": nacl, "ba2coge2o7": ba2coge2o7}
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", type=pathlib.Path)
    parser.add_argument("--keep", type=pathlib.Path)
    parser.add_argument("sets", nargs="*")
    arguments = parser.parse_intermixed_args()
    chosen = arguments.sets or list(sets)
    if unknown := set(chosen) - set(sets):
        parser.error(f"unknown: {', '.join(unknown)}")
    build = ["cargo", "build", "--release", "-q", "--manifest-path", ROOT / "Cargo.toml"]
    subprocess.run([*build, "-p", "braggfit-cli"], check=True)
    subprocess.run([*build, "-p", "braggfit-engine", "--examples"], check=True)
    with tempfile.TemporaryDirectory() as scratch:
        work = arguments.keep or pathlib.Path(scratch)
        work.mkdir(parents=True, exist_ok=True)
        run = Run(arguments.directory.resolve(), work.resolve())
        steps = [sets[name](run) for name in chosen]
        for step in steps:
            next(step)
        run.refine()
        for step in steps:
            next(step, None)
    sys.exit(run.failed)


main()
