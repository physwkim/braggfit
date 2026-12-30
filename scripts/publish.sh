#!/usr/bin/env bash
# Publishes the crates of the workspace on crates.io, each after those it needs. What is there
# already is skipped, so that it can be started again after a stop.
#
#   scripts/publish.sh --dry-run    builds every package and says what would be done; uploads nothing
#   scripts/publish.sh
#
# crates.io takes a few new names at once and then one every ten minutes; that is waited for.
set -euo pipefail
cd "$(dirname "$0")/.."

dry=
case ${1-} in
--dry-run) dry=1 ;;
"") ;;
*)
    echo "usage: $0 [--dry-run]" >&2
    exit 2
    ;;
esac
if [[ -n $(git status --porcelain) ]]; then
    echo "the tree has changes that are not committed:" >&2
    git status --short >&2
    exit 1
fi

# Lines "name version", each crate after all that it needs.
in_order() {
    cargo metadata --no-deps --locked --format-version 1 | jq -er '
        [.packages[] | {name, version, needs: [.dependencies[] | select(.path and .kind != "dev") | .name]}]
        | {left: ., done: []}
        | until(.left == [];
            (.done | map(.name)) as $names
            | (.left | map(select(.needs - $names == []))) as $next
            | if $next == [] then error("the crates need each other in a ring") else . end
            | {left: (.left - $next), done: (.done + $next)})
        | .done[] | "\(.name) \(.version)"'
}

published() {
    local name=$1 version=$2 answer code
    answer=$(curl -sS --retry 3 -w '\n%{http_code}' "https://index.crates.io/${name:0:2}/${name:2:2}/$name")
    code=${answer##*$'\n'}
    case $code in
    200) jq -e --arg version "$version" -s 'any(.vers == $version)' <<<"${answer%$'\n'*}" >/dev/null ;;
    404) return 1 ;;
    *)
        echo "crates.io answers $code for $name" >&2
        exit 1
        ;;
    esac
}

publish() {
    local name=$1 log until seconds
    log=$(mktemp)
    while ! cargo publish --locked -p "$name" 2>&1 | tee "$log"; do
        until=$(sed -nE 's/.*429.*try again after (.* GMT).*/\1/p' <(tr '\n' ' ' <"$log"))
        rm "$log"
        [[ -n $until ]] || return 1
        seconds=$(($(date -d "$until" +%s) - $(date +%s) + 5))
        echo "crates.io asks to wait until $until"
        ((seconds <= 0)) || sleep "$seconds"
    done
    rm -f "$log"
}

crates=$(in_order)
[[ -z $dry ]] || cargo publish --workspace --locked --dry-run
while read -r name version <&3; do
    if published "$name" "$version"; then
        echo "$name $version is on crates.io already"
    elif [[ -n $dry ]]; then
        echo "$name $version would be published"
    else
        publish "$name"
    fi
done 3<<<"$crates"
