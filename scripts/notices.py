"""Collect package metadata and available notices for one locked build target."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
platform, destination = sys.argv[1:]
packages = json.loads(subprocess.check_output([
    "cargo", "metadata", "--format-version", "1", "--locked", "--filter-platform", platform
], cwd=root))["packages"]
notices = {}
model = next(pkg for pkg in packages if pkg["name"] == "reshiki-model")
reshiki = Path(model["manifest_path"]).parents[2]
upstream = reshiki / "licenses/rust"
upstream_index = json.loads((upstream / "manifest.json").read_text())
supplements = root / "notices/rust"
by_version = json.loads((supplements / "manifest.json").read_text())


def register(name, body):
    notices.setdefault(body.strip(), []).append(name)


parts = [
    "ReNMR · MIT OR Apache-2.0", (root / "LICENSE-MIT").read_text(),
    (root / "LICENSE-APACHE").read_text(),
    "Example acquisition and molecule · CC0 1.0",
    (root / "fixtures/README.md").read_text().split("## Positional isomers")[0],
    "Fira Sans Regular · Digitized data copyright 2012-2016, The Mozilla Foundation and Telefonica S.A.",
    (root / "notices/FiraSans-OFL.txt").read_text(),
    "Iced Icons · Copyright (C) 2020 by original authors @ fontello.com",
    f"Cargo package inventory for {platform}, including build and test dependencies",
]
parts.append((root / "notices/ReShiki-MIT.txt").read_text())
# The drawing scene embeds ReShiki templates, chemical data and fonts.
# Read attribution from the same pinned checkout as the Cargo dependency.
for rel in ["LICENSE", "NOTICE", "LICENSE-MIT", "LICENSE-APACHE"]:
    register("ReShiki " + rel, (reshiki / rel).read_text())
for group in ["inchi", "rdkit", "centres", "cpython", "stdlib", "amd-win-libm",
              "oklab", "iced", "liberation-fonts", "vesta-colors", "dejavu-fonts"]:
    for f in sorted((reshiki / "licenses" / group).rglob("*")):
        if f.is_file():
            register(str(f.relative_to(reshiki)), f.read_text())
for pkg in packages:
    if not pkg["source"]:
        continue
    name = f'{pkg["name"]} {pkg["version"]}'
    directory = Path(pkg["manifest_path"]).parent
    authors = ", ".join(pkg["authors"])
    license_id = pkg["license"]
    parts.append(f'{name} · {license_id}\n{authors}\n{pkg["repository"] or "https://crates.io/crates/" + pkg["name"]}')
    paths = sorted(p for p in directory.iterdir() if p.is_file() and
                   p.name.lower().startswith(("license", "licence", "notice", "copying", "unlicense")))
    for path in paths:
        register(name, path.read_text(encoding="utf-8"))
    if not paths:
        if pkg["name"].startswith("reshiki-") and reshiki in directory.parents:
            continue
        key = f'{pkg["name"]}@{pkg["version"]}'
        source, supplement = ((supplements, by_version[key]) if key in by_version
                              else (upstream, upstream_index.get(key)))
        if not supplement or supplement["license"] != license_id:
            raise RuntimeError(f"Review notice for {name} ({license_id})")
        for entry in supplement["files"]:
            body = (source / entry["path"]).read_bytes()
            if hashlib.sha256(body).hexdigest() != entry["sha256"]:
                raise RuntimeError(f"Notice checksum mismatch for {name}")
            register(name, body.decode())
for body, names in notices.items():
    parts.extend([", ".join(names), body])
Path(destination).write_text("\n\n".join(parts) + "\n", encoding="utf-8")
