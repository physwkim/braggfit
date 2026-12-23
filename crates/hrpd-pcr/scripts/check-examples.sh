#!/usr/bin/env bash
# check-examples.sh DIR: read every control file below DIR, whole and damaged.
set -euo pipefail
[ $# -eq 1 ] || { echo "usage: $0 DIR" >&2; exit 2; }
directory=$(realpath -- "$1")
cd "$(dirname "$0")/.."
status=0
cargo run --release --quiet -p hrpd-cli --bin hrpd-pcr -- check "$directory" || status=$?
HRPD_PCR_EXAMPLES=$directory cargo test --release --quiet --test damage -- --ignored --nocapture
exit $status
