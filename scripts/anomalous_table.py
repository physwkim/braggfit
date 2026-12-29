"""Writes crates/braggfit-engine/data/anomalous.txt from EPDL2025.ALL.

python3 -I scripts/anomalous_table.py EPDL2025.ALL > crates/braggfit-engine/data/anomalous.txt

Source: https://nuclear.llnl.gov/EPICS/ENDF2025/EPDL2025.ALL, SHA-256 SOURCE_SHA256 below.
f'' is the optical theorem applied to the photoelectric cross section (MF 23, MT 522); the
form factors that the same library tabulates (MF 27, MT 505 and 506) differ from
International Tables C 4.2.6 by up to half and are not used. f' is the dispersion integral of f''
plus E_tot/mc^2 (Kissel & Pratt, Acta Cryst. A46 (1990) 170), with the total binding energy
E_tot of Lunney, Pearson & Thibault, Rev. Mod. Phys. 75 (2003) 1021, eq. (A4). The atomic mass is
that of the library's section headers, given there in neutron masses.
"""

import hashlib
import math
import sys
from bisect import bisect_right
from multiprocessing import Pool

SOURCE_SHA256 = "59bbd8c559685dda0bf0de2762bc43126f599cd154d635940f17b6a59c1c43fd"
ELEMENTS = range(1, 99)
LOW, HIGH = 3.0e3, 1.2e5  # eV
CUTOFF = 1.0e6  # eV; the photoelectric f'' above it does not fall and has no finite integral
CLOSEST = 2.0e-3  # of the edge energy: no table point is nearer to an edge
HC = 12398.41984  # eV A
RADIUS = 2.8179403e-5  # A
REST = 510998.95  # eV
BARN = 1.0e-8  # A^2
NEUTRON = 1.00866491595  # u


def number(field):
    field = field.strip()
    for i in range(1, len(field)):
        if field[i] in "+-" and field[i - 1] not in "eE":
            return float(field[:i] + "e" + field[i:])
    return float(field or 0)


def curve(lines):
    fields = [number(line[i : i + 11]) for line in lines[1:] for i in range(0, 66, 11)]
    regions, points = int(fields[4]), int(fields[5])
    if regions != 1 or int(fields[7]) != 2:
        raise SystemExit("not one region of linear interpolation")
    fields = fields[12 : 12 + 2 * points]
    return fields[::2], fields[1::2]


def read(path):
    raw = open(path, "rb").read()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise SystemExit("not the expected release of EPDL2025.ALL")
    sections = {}
    for line in raw.decode("ascii").splitlines():
        if line[70:72] == "23" and line[72:75].strip() not in ("", "0"):
            sections.setdefault((int(line[66:70]), int(line[72:75])), []).append(line)
    total, masses, edges = {}, {}, {}
    for (_, reaction), lines in sections.items():
        z = round(number(lines[0][:11]) / 1000)
        if reaction == 522:
            total[z] = curve(lines)
            masses[z] = number(lines[0][11:22]) * NEUTRON
        elif 534 <= reaction <= 572:
            edges.setdefault(z, []).append(curve(lines)[0][0])
    return [(z, masses[z], *total[z], sorted(edges[z])) for z in ELEMENTS]


def table(element):
    z, mass, energies, cross_sections, edges = element
    absorbed = [e * s * BARN / (2 * RADIUS * HC) for e, s in zip(energies, cross_sections)]
    count = bisect_right(energies, CUTOFF)
    segments = []
    for i in range(count - 1):
        a, b = energies[i], energies[i + 1]
        if b > a:
            slope = (absorbed[i + 1] - absorbed[i]) / (b - a)
            segments.append((a, b, absorbed[i] - slope * a, slope))
    binding = 14.4381 * z**2.39 + 1.55468e-6 * z**5.35

    def imaginary(e):
        i = bisect_right(energies, e)
        a, b = energies[i - 1], energies[i]
        return absorbed[i - 1] + (absorbed[i] - absorbed[i - 1]) * (e - a) / (b - a)

    def real(e):
        # P int E' (c + m E') / (E^2 - E'^2) dE' over each segment.
        total = 0.0
        for a, b, c, m in segments:
            below, above = math.log(abs(e - a) / abs(e - b)), math.log((e + b) / (e + a))
            total += 0.5 * c * (below - above) + m * (a - b + 0.5 * e * (below + above))
        return 2 / math.pi * total - binding / REST

    known = {}

    def at(e):
        if e not in known:
            # A point on a node of the source would be a pole of two segments.
            shifted = e
            while any(abs(shifted - x) < 1e-6 for x in energies[max(0, bisect_right(energies, e) - 2) :][:4]):
                shifted *= 1 + 1e-8
            known[e] = (real(shifted), imaginary(shifted))
        return known[e]

    def refine(a, b):
        middle = math.sqrt(a * b)
        (fa, ga), (fm, gm), (fb, gb) = at(a), at(middle), at(b)
        good = abs(fm - (fa + fb) / 2) < 0.005 and abs(gm - math.sqrt(ga * gb)) < 0.002 * gm + 1e-5
        if good and b / a < 1.2:
            return [a]
        return refine(a, middle) + refine(middle, b)

    inside = [e for e in edges if LOW / (1 + CLOSEST) < e < HIGH * (1 + CLOSEST)]
    starts = [LOW] + [e * (1 + CLOSEST) for e in inside]
    ends = [e * (1 - CLOSEST) for e in inside] + [HIGH]
    out = [f"{z} {mass:.3f} {' '.join(f'{e:.0f}' for e in inside)}".rstrip()]
    for a, b in zip(starts, ends):
        if a < b:
            nodes = refine(a, b) + [b]
            values = ((e, *at(e)) for e in nodes)
            out.append(" ".join(f"{e:.1f},{f:.4f},{g:.4g}" for e, f, g in values))
    return "\n".join(out)


if __name__ == "__main__":
    elements = read(sys.argv[1])
    print("# f' and f'' derived from EPDL2025 (D. E. Cullen, LLNL) by scripts/anomalous_table.py;")
    print("# CC BY 4.0, see THIRD-PARTY-NOTICES.md. For each element: Z, atomic mass (u), edges in eV,")
    print("# then between edges one line of energy (eV), f', f''.")
    with Pool(8) as pool:
        for text in pool.imap(table, elements):
            print(text)
