"""Validate the complete distribution set and write a SHA-256 manifest."""
import argparse
from hashlib import file_digest
from pathlib import Path
import re
import sys
import tomllib
from zipfile import BadZipFile, ZipFile

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--dev", action="store_true", help="Verify development archives by full commit SHA")
parser.add_argument("revision", metavar="TAG_OR_SHA")
parser.add_argument("dist", type=Path, nargs="?")
args = parser.parse_args()
dist = args.dist
if args.dev:
    if not re.fullmatch("[0-9a-f]{40}", args.revision):
        parser.error("Expected a full 40-character lowercase commit SHA")
    if dist is None:
        parser.error("Development verification requires an archive directory")
    tag = f"dev-{args.revision[:12]}"
    dev_files = {"COMMIT.txt": (args.revision + "\n").encode(),
                 "ReNMR-DE.html": (root / "docs/ReNMR-DE.html").read_bytes()}
else:
    tag = args.revision
    version = tomllib.loads((root / "Cargo.toml").read_text())["workspace"]["package"]["version"]
    if tag != f"v{version}":
        sys.exit(f"Expected tag v{version} from Cargo.toml, got {tag}")
    if not (root / ".github/release-notes" / f"{tag}.md").is_file():
        sys.exit(f"Missing release notes for {tag}")
    if dist is None:
        print(tag)
        sys.exit(0)

platforms = {"linux-x86_64": "renmr", "macos-arm64": "ReNMR.app/Contents/MacOS/ReNMR",
             "macos-x86_64": "ReNMR.app/Contents/MacOS/ReNMR", "web": "ReNMR.html",
             "windows-x86_64": "renmr.exe"}
expected = {f"ReNMR-{tag}-{p}.zip": program for p, program in platforms.items()}
actual = {f.name for f in dist.iterdir()} - {"SHA256SUMS"}
if actual != expected.keys():
    sys.exit(f"Missing archives {sorted(expected.keys() - actual)}, unexpected files {sorted(actual - expected.keys())}")

checksums = []
for name in sorted(expected):
    path = dist / name
    try:
        with ZipFile(path) as archive:
            members = archive.namelist()
            if not members or archive.testzip() is not None:
                sys.exit(f"Empty or damaged archive {name}")
            if args.dev:
                prefix = path.stem + "/"
                if any(not member.startswith(prefix) for member in members):
                    sys.exit(f"Unexpected directory in {name}")
                if prefix + expected[name] not in members:
                    sys.exit(f"Missing {expected[name]} in {name}")
                for filename, data in dev_files.items():
                    if prefix + filename not in members or archive.read(prefix + filename) != data:
                        sys.exit(f"Missing or incorrect {filename} in {name}")
    except BadZipFile as error:
        sys.exit(f"Cannot read {name} ({error})")
    with path.open("rb") as stream:
        checksums.append(f"{file_digest(stream, 'sha256').hexdigest()}  {name}\n")
(dist / "SHA256SUMS").write_text("".join(checksums), encoding="utf-8", newline="\n")
