#!/usr/bin/env bash
# check-examples.sh DIR: read every control file below DIR, whole and damaged.
set -euo pipefail
[ $# -eq 1 ] || { echo "usage: $0 DIR" >&2; exit 2; }
directory=$(realpath -- "$1")
cd "$(dirname "$0")/.."
# With the checks of a debug build: a sum that wraps shows only there.
export CARGO_PROFILE_RELEASE_DEBUG_ASSERTIONS=true CARGO_PROFILE_RELEASE_OVERFLOW_CHECKS=true
status=0
cargo run --release --quiet --bin braggfit-pcr -- check "$directory" || status=$?
BRAGGFIT_PCR_EXAMPLES=$directory cargo test --release --quiet --test pcr damage::files_of_a_directory -- --ignored --nocapture
exit $status
