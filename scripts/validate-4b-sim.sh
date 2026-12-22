#!/usr/bin/env bash
# Refine the simulated 4B LaB6 patterns and compare with their truth, then compare the scatter of
# ten repeats with the reported esds.
#   scripts/validate-4b-sim.sh <directory with lab6*.xye and repeats/>
#
# Allowed deviations from the truth, derived before the first run:
#   a     0 ± 2 ppm             centroids of the data 0.3 ± 0.28 ppm, strip-length skew 0.2 ppm
#   zero  0 ± 0.0001°           centroids 0.000008 ± 0.000018°, skew 0.000012°
#   x(B)  +0.000098 ± 0.0008
#   Uiso  La +0.000125 ± 0.000035, B -0.000594 ± 0.00033
# The offsets are the model's: the simulation has f′, f″ (x 0.000002, La 0.000036, B 0.000027) and
# takes f0 from the XOP table, not Waasmaier & Kirfel's (x 0.0001, La 0.00016, B 0.00062). The
# widths are 3σ of the counting noise and 0.6 % of flat-field noise per channel.
set -euo pipefail
data=$(cd "${1:?directory of the simulated patterns}" && pwd)
root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cargo build --release -q --manifest-path "$root/Cargo.toml"
export root data work

run() {
    name=$1 method=$2 file=$3 axial=$4
    # mythen-reduce bins as wide as the step, which only some file names carry.
    bin=$(grep -o '0\.0[0-9]*' <<<"$file" || echo 0.003)
    sed -e "s|^file = .*|file = \"$data/$file\"|" \
        -e "s|^sampling = .*|sampling = { bin_width = $bin }|" \
        -e "s|^cif = .*|cif = \"$root/examples/LaB6.cif\"|" \
        "$root/examples/lab6-4b-sim.toml" >"$work/$name.toml"
    [[ $axial == off ]] || sed -i "s|^polarization = .*|&\naxial = [0.0, 0.00525]|" "$work/$name.toml"
    [[ $method == rietveld ]] ||
        sed -i -e '/^\[\[stage\]\]$/{N;/uiso/d}' -e 's|"LaB6/scale", ||' "$work/$name.toml"
    code=0
    start=$(date +%s.%N)
    "$root/target/release/hrpd" "$method" "$work/$name.toml" >"$work/$name.log" 2>&1 || code=$?
    echo "exit $code $(awk "BEGIN { print $(date +%s.%N) - $start }")" >>"$work/$name.log"
}
export -f run

{
    echo rietveld-0.003 rietveld lab6.xye off
    echo rietveld-0.004 rietveld lab6-0.004.xye off
    echo rietveld-0.010 rietveld lab6-0.010.xye off
    echo lebail-0.003 lebail lab6.xye off
    echo lebail-0.010 lebail lab6-0.010.xye off
    echo axial-0.003 rietveld lab6.xye on
    for step in 0.003 0.010; do
        for i in 01 02 03 04 05 06 07 08 09 10; do
            echo "rep-$step-$i" rietveld "repeats/rep$i-$step.xye" off
        done
    done
} | xargs -P $((($(nproc) + 7) / 8)) -L 1 bash -c 'run "$@"' _

echo "deviation from the truth; esds as reported"
failed=0
for name in rietveld-0.003 rietveld-0.004 rietveld-0.010 lebail-0.003 lebail-0.010 axial-0.003; do
    awk -v name="$name" '
        function abs(x) { return x < 0 ? -x : x }
        /^== stage/ { delete v; delete e }
        $3 == "esd" { v[$1] = $2; e[$1] = $4 }
        $1 == "Rp" { fit = $3 " " $4 " chi2 " $8 }
        $1 == "exit" { code = $2; seconds = $3 }
        function show(p, truth, offset, limit, scale, unit) {
            if (!(p in v)) return
            d = (v[p] - truth) * scale
            printf "  %-13s %+10.5f %s  esd %.5f  allowed %g ± %g\n", p, d, unit, e[p] * scale, offset, limit
            if (abs(d - offset) > limit) bad = 1
        }
        END {
            printf "%s: exit %s, %s, %.1f s\n", name, code, fit, seconds
            show("LaB6/a", 4.156826, 0, 2, 1e6 / 4.156826, "ppm")
            show("pattern/zero", 0, 0, 0.1, 1000, "mdeg")
            show("LaB6/B/x", 0.1977, 0.000098, 0.0008, 1, "")
            show("LaB6/La/uiso", 0.00486, 0.000125, 0.000035, 1, "")
            show("LaB6/B/uiso", 0.01186, -0.000594, 0.00033, 1, "")
            if (name ~ /^axial/) {
                print "  not judged: the data have the axial shift removed, about +18 ppm and +1.3 mdeg expected"
                exit code != 0
            }
            print (code || bad) ? "  FAIL" : "  pass"
            exit code || bad
        }' "$work/$name.log" || failed=1
done

echo "standard deviation of ten repeats / mean reported esd (each ± 0.24)"
for step in 0.003 0.010; do
    awk '
        FNR == 1 { files++ }
        /^== stage/ { delete seen }
        $3 == "esd" { v[files, $1] = $2; e[files, $1] = $4; names[$1] }
        $1 == "exit" && $2 != 0 { bad++ }
        END {
            for (p in names) {
                m = s = q = 0
                for (i = 1; i <= files; i++) { m += v[i, p] / files; q += e[i, p] / files }
                for (i = 1; i <= files; i++) s += (v[i, p] - m) ^ 2 / (files - 1)
                printf "  %-24s %.2f\n", p, sqrt(s) / q | "sort"
                all += s / q ^ 2; n++
            }
            close("sort")
            printf "  rms over all parameters  %.2f   (%d repeats, %d not converged)\n", sqrt(all / n), files, bad
        }' "$work"/rep-$step-*.log | sed "1i step $step"
done
exit $failed
