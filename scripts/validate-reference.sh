#!/usr/bin/env bash
# Compare absorption, transparency, preferred orientation and f′, f″ with independently computed
# tables, which are not part of the repository.
#   scripts/validate-reference.sh <directory with cylinder.csv, plate.csv, plate_transparency.csv,
#                                  march.csv and anomalous.csv>
#
# Allowed: 0.1 % for everything that has a definition. f′ and f″ differ between published
# tabulations, so f′ must lie within 0.02 electrons (the interpolation error of the table) of the
# range of the sources with the same relativistic term as ours, 3/5 of Cromer & Liberman's, and f″
# within 5 % of the range of all sources.
set -euo pipefail
tables=$(cd "${1:?directory of the tables}" && pwd)
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

cif() {
    cat >"$work/$1.cif" <<CIF
data_p
_cell_length_a $3
_cell_length_b $4
_cell_length_c $5
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma $6
_symmetry_space_group_name_H-M '$2'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
O1 O 0 0 0 0.01
CIF
}
# march.csv does not name this cell; its angles (60.2767° for 011) give c/a = 1.5169.
cif P-3m1 'P -3 m 1' 3.142 3.142 4.766 120
cif Fm-3m 'F m -3 m' 5.4649 5.4649 5.4649 90
cif Pnma 'P n m a' 8.482 5.398 6.959 90

failed=0
cargo run --release -q --manifest-path "$root/Cargo.toml" -p braggfit-engine --example reference -- \
    "$tables" "$work" || failed=1
python3 -I - "$root/crates/braggfit-engine/data/anomalous.txt" "$tables/anomalous.csv" <<'PY' || failed=1
import csv, math, sys

ours, z = {}, None
for line in open(sys.argv[1]):
    if line.startswith("#"):
        continue
    if "," in line:
        ours[z].append([tuple(map(float, node.split(","))) for node in line.split()])
    else:
        z = int(line.split()[0])
        ours[z] = []
worst = {"f′": (-1.0, ""), "f″": (-1.0, "")}
count = 0
for row in csv.DictReader(open(sys.argv[2])):
    energy = float(row["energy_eV"])
    branch = next(b for b in ours[int(row["Z"])] if b[0][0] <= energy <= b[-1][0])
    high = next(i for i in range(1, len(branch)) if branch[i][0] >= energy)
    a, b = branch[high - 1], branch[high]
    t = math.log(energy / a[0]) / math.log(b[0] / a[0])
    real, imaginary = a[1] + t * (b[1] - a[1]), a[2] * (b[2] / a[2]) ** t
    same = [float(row["fp_" + k]) for k in ("FFAST_3/5CL", "CXRO", "CL_KP", "BC") if row["fp_" + k]]
    every = [float(row["fpp_" + k]) for k in ("FFAST", "CXRO", "SASAKI", "CL_KP", "BC") if row["fpp_" + k]]
    count += 1
    for name, value, sources in (("f′", real, same), ("f″", imaginary, every)):
        outside = max(min(sources) - value, value - max(sources), 0.0)
        if name == "f″":
            outside /= sum(sources) / len(sources)
        at = f"{row['element']} {row['line']}: {value:.4f}, sources {min(sources):.4f} to {max(sources):.4f}"
        worst[name] = max(worst[name], (outside, at))
failed = False
for name, limit, unit in (("f′", 0.02, "electrons"), ("f″", 0.05, "relative")):
    outside, at = worst[name]
    failed |= outside > limit
    print("FAIL" if outside > limit else "pass", f" {name}: {count} values, {outside:.4f} ({unit}) outside the sources at most, at {at}")
sys.exit(failed)
PY
exit $failed
