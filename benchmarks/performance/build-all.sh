#!/bin/sh
# Build the pinned C reference and every Rust snapshot without switching branches.
# Run from the repository root. The output directory must be new.
set -eu
if [ "$#" -ne 2 ]; then
    echo "Usage: sh benchmarks/performance/build-all.sh EPANET_GIT_REPO NEW_OUTPUT_DIR" >&2
    exit 2
fi
bench=$(dirname "$0")
mkdir "$2"
out=$(cd "$2" && pwd)
sh "$bench/build-c.sh" "$1" "$out/reference"
cp "$out/reference/epanet-bench" "$out/"
while read -r stage commit; do
    src="$out/src-$stage"
    mkdir "$src"
    git archive -o "$src/source.tar" "$commit" Cargo.lock Cargo.toml src
    tar -xf "$src/source.tar" -C "$src"
    # git archive preserves historical timestamps. Force a new library build
    # when reusing third-party artifacts across commits of the same version.
    touch "$src/src/lib.rs"
    sh "$bench/build-rs.sh" "$src" "$out/target" "$out/rs$stage"
    if ! grep -Fq "/src-$stage/src/lib.rs" "$out/target/release/libepanet_rs.d"; then
        echo "Cargo did not build the source for step $stage" >&2
        exit 1
    fi
done < "$bench/commits.txt"
