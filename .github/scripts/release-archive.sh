#!/usr/bin/env bash
# Packs the programs in target/release, with the licences that .github/scripts/licences.py has written
# into a folder as <target>.txt, into dist/braggfit-<version>-<target>, a .zip for Windows and
# a .tar.gz otherwise, unpacks that again and asks each program for its version and its help.
#
#   .github/scripts/release-archive.sh x86_64-unknown-linux-gnu licences
set -euo pipefail
cd "$(dirname "$0")/../.."
target=$1
licences=$2
programs=(braggfit braggfit-gui braggfit-pcr)
version=$(cargo metadata --no-deps --locked --format-version 1 |
    jq -er '.packages[] | select(.name == "braggfit") | .version' | tr -d '\r')
name=braggfit-$version-$target
exe=
[[ $target != *windows* ]] || exe=.exe

work=$(mktemp -d)
trap 'rm -r "$work"' EXIT
mkdir -p dist "$work/pack/$name/docs" "$work/unpacked"
for program in "${programs[@]}"; do
    cp "${CARGO_TARGET_DIR:-target}/release/$program$exe" "$work/pack/$name/"
done
cp README.md CHANGELOG.md LICENSE-APACHE LICENSE-MIT LICENSE-PhaseSmith THIRD-PARTY-NOTICES.md "$work/pack/$name/"
cp "$licences/$target.txt" "$work/pack/$name/THIRD-PARTY-LICENSES.txt"
cp "$licences/rust-standard-library.html" "$work/pack/$name/"
cp docs/guide.pdf "$work/pack/$name/docs/"

if [[ -n $exe ]]; then
    archive=$PWD/dist/$name.zip
    rm -f "$archive"
    (cd "$work/pack" && 7z a -bso0 "$archive" "$name")
    (cd "$work/unpacked" && 7z x -bso0 "$archive")
else
    archive=$PWD/dist/$name.tar.gz
    # macOS adds files of its own otherwise.
    COPYFILE_DISABLE=1 tar -czf "$archive" -C "$work/pack" "$name"
    tar -xzf "$archive" -C "$work/unpacked"
fi

cd "$work/unpacked/$name"
for program in "${programs[@]}"; do
    said=$("./$program$exe" --version | tr -d '\r')
    echo "$said"
    [[ $said == "$program $version" ]]
    "./$program$exe" --help >help.txt
    grep -q "Usage: $program" help.txt
done
ls -l "$archive"
