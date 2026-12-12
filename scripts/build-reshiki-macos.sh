#!/bin/sh
# Build the host's committed sources without modifying its worktree or lockfile.
set -eu
cd "$(dirname "$0")/.."
root=$PWD
for python in python3 python3.14 python3.13 python3.12 python3.11; do
    if "$python" -c 'import tomllib' 2>/dev/null; then break; fi
done
"$python" -c 'import tomllib' || { echo 'ReShiki packaging requires Python 3.11 or later' >&2; exit 1; }
host=${1:-../ReShiki}
revision=$(git -C "$host" rev-parse "${2:-590f0618d4bee968e4e95df8c7cc3dadf1500bff}^{commit}")
echo "Building ReShiki $revision with ReNMR"
build=$(mktemp -d "${TMPDIR:-/tmp}/renmr-host.XXXXXXXX")
trap 'rm -rf "$build"' EXIT
git -C "$host" archive --format=tar "$revision" -o "$build/host.tar"
mkdir "$build/ReShiki"
tar -xf "$build/host.tar" -C "$build/ReShiki"
ln -s "$root" "$build/renmr"
cd "$build/ReShiki"
git apply "$root/integrations/reshiki/renmr.patch"
export CARGO_TARGET_DIR="$root/target"
cargo build --release --bin reshiki --features renmr
export APP_PATH="$root/target/release/ReShiki-NMR.app"
"$python" "$root/scripts/package-reshiki.py"
cd "$root"
python3 scripts/notices.py "$(rustc -vV | awk '/^host:/ {print $2}')" "$APP_PATH/Contents/Resources/ReNMR-NOTICES.txt"
codesign --force --deep --sign - "$APP_PATH"
codesign --verify --deep --strict "$APP_PATH"
echo "$APP_PATH"
