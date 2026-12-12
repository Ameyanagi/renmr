#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
profile=${1:-release}
case "$profile" in
  release) cargo build --locked --release --bin renmr ;;
  debug) cargo build --locked --bin renmr ;;
  *) echo "Use debug or release" >&2; exit 2 ;;
esac
dir="${CARGO_TARGET_DIR:-target}/$profile"
app="$dir/ReNMR.app"
mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources"
cp "$dir/renmr" "$app/Contents/MacOS/ReNMR"
package=$(cargo pkgid --locked -p renmr-desktop)
version=${package##*@}
cat > "$app/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleIdentifier</key><string>dev.reshiki.renmr</string>
<key>CFBundleName</key><string>ReNMR</string>
<key>CFBundleExecutable</key><string>ReNMR</string>
<key>CFBundlePackageType</key><string>APPL</string>
<key>CFBundleShortVersionString</key><string>$version</string>
<key>CFBundleVersion</key><string>$version</string>
<key>NSHighResolutionCapable</key><true/>
</dict></plist>
PLIST
cp LICENSE-* fixtures/README.md "$app/Contents/Resources/"
python3 scripts/notices.py "$(rustc -vV | awk '/^host:/ {print $2}')" "$app/Contents/Resources/NOTICES.txt"
codesign --force --sign - "$app"
echo "$app"
