#!/usr/bin/env bash
# Magnetic form factors <j0>, <j2>, <j4> of 95 ions, from neutronpy, for `braggfit::magnetic`.
#
# The coefficients are those of P. J. Brown, published by the Institut Laue-Langevin
# (https://www.ill.eu/sites/ccsl/ffacts/ffachtml.html) and in International Tables for
# Crystallography C, 4.4.5; neutronpy adds Ce3+ after M. Blume et al., J. Chem. Phys. 37, 1245 (1962).
#
# LICENCE NOT SETTLED: neutronpy is under the MIT licence, but nothing shows that this covers the
# tables, and the ILL pages state no licence. BraggFit therefore does not ship them. Whether your use
# is allowed is for you to judge; do not commit or pass on the file.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
out=$root/data/magnetic-form-factors
commit=44ca74a0bef25c03397a77aafb359bb257de1fe6
mkdir -p "$out"
curl -fsSL -o "$out/magnetic_form_factors.json" \
    "https://raw.githubusercontent.com/neutronpy/neutronpy/$commit/neutronpy/database/magnetic_form_factors.json"
echo "ad8ea990e12c27d323c226d3f6cdbd67b7e82b9d743769a5fda0157a249765b8  $out/magnetic_form_factors.json" |
    sha256sum -c -
