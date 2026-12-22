#!/usr/bin/env bash
# Refine every SRM 660c pattern with examples/lab6.toml and compare `a` with the certificate:
# 4.156826 Å at 22.5 °C, 6.4e-6 /K, specimens measured at 20.85 °C.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
data=$root/data/nist660c
cargo build --release -q --manifest-path "$root/Cargo.toml"
passed=0
total=0
for pattern in "$data"/*.xye; do
    name=$(basename "$pattern" .xye)
    sed -e "s|^file = .*|file = \"$pattern\"|" \
        -e "s|^cif = .*|cif = \"$root/examples/LaB6.cif\"|" \
        "$root/examples/lab6.toml" >"$data/$name.toml"
    code=0
    "$root/target/release/hrpd" rietveld "$data/$name.toml" >"$data/$name.log" 2>&1 || code=$?
    total=$((total + 1))
    a=$(awk '$1 == "LaB6/a" { a = $2; e = $4 } END { print a, e }' "$data/$name.log")
    if [[ $code == 0 ]] && awk -v a="${a% *}" 'BEGIN {
        t = 4.156826 * (1 - 6.4e-6 * (22.5 - 20.85)); d = a - t; exit !(d <= 0.0002 && d >= -0.0002) }'; then
        verdict=pass
        passed=$((passed + 1))
    else
        verdict=FAIL
    fi
    echo "$name exit=$code a,esd=$a $verdict"
done
echo "$passed of $total within 0.0002 Å of 4.156782 Å"
[[ $passed == "$total" ]]
