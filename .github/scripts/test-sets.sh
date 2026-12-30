#!/usr/bin/env bash
# Checks that the profiles ci, weekly and by-hand of .config/nextest.toml share out all tests.
# Arguments go to `cargo nextest list`: --features gui, or --archive-file and what belongs to it.
set -euo pipefail
sets=$(mktemp -d)
trap 'rm -r "$sets"' EXIT

list() {
    cargo nextest list --message-format oneline --color never "$@" | sort
}

list "$@" --run-ignored all --ignore-default-filter >"$sets/all"
for profile in ci weekly by-hand; do
    list "$@" --run-ignored all --profile "$profile" >"$sets/$profile"
    echo "$profile: $(wc -l <"$sets/$profile")"
done
echo "all: $(wc -l <"$sets/all")"
[[ -s $sets/all ]]

echo "in no set (-) or in two (+):"
sort "$sets"/{ci,weekly,by-hand} | diff -U0 "$sets/all" -
echo "ignored, but in ci:"
list "$@" --profile ci | diff - "$sets/ci"
echo "none"
