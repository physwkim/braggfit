#!/usr/bin/env bash
# NIST SRM 660c certification patterns, doi:10.18434/mds2-2315 (https://www.nist.gov/open/license).
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
out=$root/data/nist660c
mkdir -p "$out"
curl -fsSL -o "$out/srm660c.zip" \
    https://data.nist.gov/od/ds/mds2-2315/srm_660c_cifs_20201029_081700.zip
echo "92034d06498161db365420831fe35d91ec18bad4ed17385329a1761658da2c42  $out/srm660c.zip" |
    sha256sum -c -
python3 -I "$root/scripts/nist_660c_to_xye.py" "$out/srm660c.zip" "$out"
