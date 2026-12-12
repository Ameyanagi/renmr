"""Archive a prebuilt standalone ReNMR release with its target-specific notices."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import tomllib
from zipfile import ZIP_DEFLATED, ZipFile

root = Path(__file__).resolve().parents[1]
release = root / "target/release"
dist = root / "target/dist"
native = {
    "linux-x86_64": ("renmr", "x86_64-unknown-linux-gnu"),
    "windows-x86_64": ("renmr.exe", "x86_64-pc-windows-msvc"),
}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("platform", choices=[*native, "macos-arm64", "macos-x86_64", "web"])
platform = parser.parse_args().platform
with (root / "Cargo.toml").open("rb") as manifest:
    version = tomllib.load(manifest)["workspace"]["package"]["version"]
name = f"ReNMR-v{version}-{platform}"
dist.mkdir(parents=True, exist_ok=True)
with TemporaryDirectory(dir=dist) as temporary:
    files = {license: root / license for license in ("LICENSE-MIT", "LICENSE-APACHE")}
    if platform in native:
        binary, triple = native[platform]
        files[binary] = release / binary
        notices = Path(temporary) / "NOTICES.txt"
        subprocess.run([sys.executable, "-X", "utf8", root / "scripts/notices.py",
                        triple, notices], check=True)
    elif platform == "web":
        files["ReNMR.html"] = root / "web/pkg/ReNMR.html"
        notices = root / "web/pkg/NOTICES.txt"
    else:
        # Preserve the signed contents, including the original resource seal.
        app = release / "ReNMR.app"
        if not (app / "Contents/MacOS/ReNMR").is_file():
            parser.error(f"Missing application binary in {app}")
        notices = app / "Contents/Resources/NOTICES.txt"
        for path in sorted(app.rglob("*")):
            if path.is_file():
                files[path.relative_to(release).as_posix()] = path
    files["NOTICES.txt"] = notices
    output = dist / f"{name}.zip"
    staged = Path(temporary) / output.name
    with ZipFile(staged, "w", ZIP_DEFLATED, strict_timestamps=False) as archive:
        for relative, path in files.items():
            archive.write(path, f"{name}/{relative}")
    staged.replace(output)
print(output)
