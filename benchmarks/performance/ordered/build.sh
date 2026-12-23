#!/bin/sh
# Use git archive so local changes and the current branch are left alone.
set -eu
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ] || { [ "$#" -eq 3 ] && [ "$3" != "--serial" ]; }; then
    echo "Usage: sh benchmarks/performance/ordered/build.sh EPANET_GIT_REPO NEW_OUTPUT_DIR [--serial]" >&2
    exit 2
fi
bench=$(dirname "$0")/..
mkdir "$2"
out=$(cd "$2" && pwd)
sh "$bench/build-c.sh" "$1" "$out/reference"
cp "$out/reference/epanet-bench" "$out/"
if [ "${3:-}" = "--serial" ]; then
    cat <<'REVISIONS' > "$out/revisions.txt"
orig c00e048f6be0afcb1501d28849dbf3c937a4d653
stage1 181c9e6e789f8853d6d750bd3ff2407622b91332
stage2 dd3b55b3bfb4da902648f777965ad6b35b990f9e
ordered 03282bb78be165ec7f02a42019a80e65a757df6b
REVISIONS
else
    cat <<'REVISIONS' > "$out/revisions.txt"
orig 9fe5ff6277ad4a2ee1912cf6f864325937977045
stage1 f373665bc685870e0731d965814da7b21314adbf
stage2 4765eaadee6bbda4b106a0765505e45f2633be6e
ordered 2e7d9215df337f65194f993127dbf6b76ce4f5a2
REVISIONS
fi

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
done < "$out/revisions.txt"
