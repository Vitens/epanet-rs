#!/bin/sh
# Use git archive so local changes and the current branch are left alone.
set -eu
if [ "$#" -ne 2 ]; then
    echo "Usage: sh benchmarks/performance/ordered/build.sh EPANET_GIT_REPO NEW_OUTPUT_DIR" >&2
    exit 2
fi
bench=$(dirname "$0")/..
mkdir "$2"
out=$(cd "$2" && pwd)
sh "$bench/build-c.sh" "$1" "$out/reference"
cp "$out/reference/epanet-bench" "$out/"
while read -r name commit; do
    src="$out/src-$name"
    mkdir "$src"
    git archive -o "$src/source.tar" "$commit" Cargo.lock Cargo.toml src
    tar -xf "$src/source.tar" -C "$src"
    # Cargo may otherwise reuse the previous revision's library.
    touch "$src/src/lib.rs"
    if [ "$name" = ordered ]; then
        sh "$bench/build-rs.sh" "$src" "$out/target" "$out/$name-bin" --cfg ordered
    else
        sh "$bench/build-rs.sh" "$src" "$out/target" "$out/$name-bin"
    fi
    if ! grep -Fq "/src-$name/src/lib.rs" "$out/target/release/libepanet_rs.d"; then
        echo "Cargo did not build the source for $name" >&2
        exit 1
    fi
done <<'REVISIONS'
orig 9fe5ff6277ad4a2ee1912cf6f864325937977045
stage1 f373665bc685870e0731d965814da7b21314adbf
stage2 4765eaadee6bbda4b106a0765505e45f2633be6e
ordered 2e7d9215df337f65194f993127dbf6b76ce4f5a2
REVISIONS
