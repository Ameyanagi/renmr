from pathlib import Path
import os
import json
import shutil
import plistlib
import sys
sys.path.insert(0, "scripts")
from build_release import mac_bundle

# Work only in the temporary, patched source archive created by the wrapper.
app = Path(os.environ["APP_PATH"])
supplements = Path(__file__).resolve().parents[1] / "notices/rust"
manifest = Path("licenses/rust/manifest.json")
index = json.loads(manifest.read_text())
for name, supplement in json.loads((supplements / "manifest.json").read_text()).items():
    if name.startswith("objc2-") and name.endswith("@0.3.2") and name not in index:
        index[name] = supplement
        for entry in supplement["files"]:
            destination = manifest.parent / entry["path"]
            if not destination.exists():
                shutil.copyfile(supplements / entry["path"], destination)
manifest.write_text(json.dumps(index, ensure_ascii=False, indent=2) + "\n")
mac_bundle(app, "release", features=("renmr",))
info = app / "Contents/Info.plist"
metadata = plistlib.loads(info.read_bytes())
metadata.update(CFBundleName="ReShiki-NMR", CFBundleDisplayName="ReShiki-NMR",
                CFBundleIdentifier="dev.reshiki.renmr.integration")
metadata.pop("CFBundleDocumentTypes", None)
metadata.pop("UTExportedTypeDeclarations", None)
info.write_bytes(plistlib.dumps(metadata))
