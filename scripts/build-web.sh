#!/bin/sh
set -eu
cd "$(dirname "$0")/.."

target_dir=${CARGO_TARGET_DIR:-target}
version=$(awk '/^name = "wasm-bindgen"$/ {getline; gsub(/"/, "", $3); print $3; exit}' Cargo.lock)
PATH="$target_dir/wasm-tools/bin:$PATH:${CARGO_HOME:-$HOME/.cargo}/bin"
if [ "$(wasm-bindgen --version 2>/dev/null || true)" != "wasm-bindgen $version" ]; then
    echo "Install the wasm-bindgen CLI matching Cargo.lock:" >&2
    echo "cargo install --locked --version $version --root $target_dir/wasm-tools --bin wasm-bindgen wasm-bindgen-cli" >&2
    exit 1
fi

cargo build --locked --release --package renmr-desktop --bin renmr \
    --target wasm32-unknown-unknown --target-dir "$target_dir"
wasm-bindgen "$target_dir/wasm32-unknown-unknown/release/renmr.wasm" \
    --target web --no-typescript --out-dir web/pkg

cargo build --locked --release --package renmr-worker \
    --target wasm32-unknown-unknown --target-dir "$target_dir"
wasm-bindgen "$target_dir/wasm32-unknown-unknown/release/renmr_worker.wasm" \
    --target no-modules --no-typescript --out-dir web/pkg/worker

python3 scripts/notices.py wasm32-unknown-unknown web/pkg/NOTICES.txt
python3 scripts/offline-web.py
