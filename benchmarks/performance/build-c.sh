#!/bin/sh
# Build the published toolkit from a local Git repository, ignoring local edits.
set -eu
if [ "$#" -ne 2 ]; then
    echo "Usage: sh build-c.sh EPANET_GIT_REPO NEW_WORK_DIR" >&2
    exit 2
fi
repo=$1
out=$2
bench=$(dirname "$0")
rev=444725fbf16ab28b0470ef0ed281dc4849d49583
if [ "$(git -C "$repo" rev-parse 'v2.3.5^{commit}')" != "$rev" ]; then
    echo "Expected the upstream EPANET v2.3.5 tag at $rev" >&2
    exit 1
fi

mkdir "$out"
out=$(cd "$out" && pwd)
mkdir "$out/source"
git -C "$repo" archive -o "$out/source.tar" "$rev"
tar -xf "$out/source.tar" -C "$out/source"
cmake -S "$out/source" -B "$out/build" -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTS=OFF
cmake --build "$out/build" --config Release --target epanet2 --parallel 4
"${CC:-cc}" -std=c11 -O3 -DNDEBUG -I "$out/source/include" "$bench/epanet.c" \
    "$out/build/lib/libepanet2.a" -lm -o "$out/epanet-bench"
