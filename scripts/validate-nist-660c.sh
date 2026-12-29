#!/usr/bin/env bash
# Refine every SRM 660c pattern by Rietveld and by Le Bail and compare `a` with the certificate:
# 4.156826 Å at 22.5 °C, 6.4e-6 /K, specimens measured at 20.85 °C.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
data=$root/data/nist660c
cargo build --release -q --manifest-path "$root/Cargo.toml"
export root data

run() {
    name=$1
    line=$name
    ok=1
    for method in rietveld lebail; do
        input=$root/examples/lab6.toml
        [[ $method == lebail ]] && input=$root/examples/lab6-lebail.toml
        run=$data/$name-$method
        sed -e "s|^file = .*|file = \"$data/$name.xye\"|" \
            -e "s|^cif = .*|cif = \"$root/examples/LaB6.cif\"|" "$input" >"$run.toml"
        code=0
        "$root/target/release/braggfit" "$method" "$run.toml" >"$run.log" 2>&1 || code=$?
        [[ $code == 0 ]] || ok=0
        line+=" $code $(awk '$1 == "LaB6/a" { a = $2; e = $4 } END { print a, e }' "$run.log")"
    done
    awk -v ok="$ok" '
        function abs(x) { return x < 0 ? -x : x }
        {
            t = 4.156826 * (1 - 6.4e-6 * (22.5 - 20.85))
            pass = ok && abs($3 - t) <= 0.0002 && abs($6 - t) <= 0.0002 && abs($6 - $3) <= 0.00002
            printf "%s rietveld exit=%s a=%s esd=%s d=%+.6f  lebail exit=%s a=%s esd=%s d=%+.6f %s\n",
                $1, $2, $3, $4, $3 - t, $5, $6, $7, $6 - t, pass ? "pass" : "FAIL"
        }' <<<"$line"
}
export -f run

# Each refinement uses up to 8 threads.
jobs=$((($(nproc) + 7) / 8))
result=$(for pattern in "$data"/*.xye; do basename "$pattern" .xye; done |
    xargs -P "$jobs" -I{} bash -c 'run {}' | sort)
echo "$result"
total=$(wc -l <<<"$result")
passed=$(grep -c ' pass$' <<<"$result" || true)
echo "$passed of $total: both methods within 0.0002 Å of 4.156782 Å and 0.00002 Å of each other"
[[ $passed == "$total" ]]
