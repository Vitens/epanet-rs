#!/bin/sh
# Usage from the project root: sh benchmarks/performance/examples/build.sh EPANET_GIT NEW_DIR
set -eu
bench=$(dirname "$0")/..
mkdir "$2"
out=$(cd "$2" && pwd)
sh "$bench/build-c.sh" "$1" "$out/reference"
cp "$out/reference/epanet-bench" "$out/epanet"

while read -r name revision; do
    src="$out/src-$name"
    mkdir "$src"
    git archive -o "$src/source.tar" "$revision" Cargo.lock Cargo.toml src
    tar -xf "$src/source.tar" -C "$src"
    touch "$src/src/lib.rs"
    sh "$bench/build-rs.sh" "$src" "$out/target" "$out/$name"
    grep -Fq "/src-$name/src/lib.rs" "$out/target/release/libepanet_rs.d"
done <<'REVISIONS'
baseline 45f674019e8f8c893db5d08c44cce236757a6aa9
prev c00e048f6be0afcb1501d28849dbf3c937a4d653
current 49a15bb0ff1f3cb893ba04e96f0a3dd74ebc301c
REVISIONS
