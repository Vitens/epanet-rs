#!/bin/sh
# Usage: sh build-rs.sh SOURCE_TREE TARGET_DIR EXECUTABLE [RUSTC_DRIVER_FLAGS...]
# Use a clean target directory per revision, or reuse only third-party dependencies.
set -eu
source_dir=$1
target=$2
exe=$3
shift 3
bench=$(dirname "$0")
cargo build --locked --release --lib --manifest-path "$source_dir/Cargo.toml" --target-dir "$target"
rustc "$@" --edition 2024 -C opt-level=3 -C codegen-units=1 \
    -L "dependency=$target/release/deps" \
    --extern "epanet_rs=$target/release/libepanet_rs.rlib" "$bench/rs.rs" -o "$exe"
