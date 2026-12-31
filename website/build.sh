#!/bin/sh
set -eu
cd "$(dirname "$0")"
RUSTFLAGS="${RUSTFLAGS:-} -C target-feature=+simd128" cargo build --release --target wasm32-unknown-unknown
node pack.mjs target/wasm32-unknown-unknown/release/engine.wasm index.html
