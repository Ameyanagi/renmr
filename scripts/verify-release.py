"""Validate the complete distribution set and write a SHA-256 manifest."""
from hashlib import file_digest
from pathlib import Path
import sys
import tomllib
from zipfile import BadZipFile, ZipFile

root = Path(__file__).resolve().parents[1]
version = tomllib.loads((root / "Cargo.toml").read_text())["workspace"]["package"]["version"]
tag = sys.argv[1]
if tag != f"v{version}":
    sys.exit(f"Expected tag v{version} from Cargo.toml, got {tag}")
if not (root / ".github/release-notes" / f"{tag}.md").is_file():
    sys.exit(f"Missing release notes for {tag}")
if len(sys.argv) == 2:
    print(tag)
    sys.exit(0)

dist = Path(sys.argv[2])
platforms = ["linux-x86_64", "macos-arm64", "macos-x86_64", "web", "windows-x86_64"]
expected = {f"ReNMR-{tag}-{p}.zip" for p in platforms}
actual = {f.name for f in dist.iterdir()} - {"SHA256SUMS"}
if actual != expected:
    sys.exit(f"Missing archives {sorted(expected - actual)}, unexpected files {sorted(actual - expected)}")

checksums = []
for name in sorted(expected):
    path = dist / name
    try:
        with ZipFile(path) as archive:
            if not archive.namelist() or archive.testzip() is not None:
                sys.exit(f"Empty or damaged archive {name}")
    except BadZipFile as error:
        sys.exit(f"Cannot read {name} ({error})")
    with path.open("rb") as stream:
        checksums.append(f"{file_digest(stream, 'sha256').hexdigest()}  {name}\n")
(dist / "SHA256SUMS").write_text("".join(checksums), encoding="utf-8", newline="\n")
