"""Release safety checks run without GitHub credentials or native builds."""
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import tomllib
import unittest
import zipfile

import yaml

ROOT = Path(__file__).resolve().parents[2]
VERSION = tomllib.loads((ROOT / "Cargo.toml").read_text())["workspace"]["package"]["version"]
TAG = f"v{VERSION}"
PLATFORMS = {"web", "linux-x86_64", "windows-x86_64", "macos-arm64", "macos-x86_64"}


class Distribution(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dist = Path(tmp.name)

    def verify(self, tag=TAG, *, valid=True):
        p = subprocess.run([sys.executable, str(ROOT / "scripts/verify-release.py"), tag, str(self.dist)],
                           text=True, capture_output=True)
        self.assertEqual(p.returncode == 0, valid, p.stderr)
        return p.stderr

    def create_archives(self):
        for platform in PLATFORMS:
            with zipfile.ZipFile(self.dist / f"ReNMR-{TAG}-{platform}.zip", "w") as package:
                package.writestr("example", platform)

    def test_manifest_is_exact_and_repeatable(self):
        self.create_archives()
        self.verify()
        self.verify()
        expected = [f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}"
                    for path in sorted(self.dist.glob("*.zip"))]
        self.assertEqual((self.dist / "SHA256SUMS").read_text().splitlines(), expected)

    def test_rejects_wrong_version_missing_extra_or_corrupt_artifact(self):
        self.create_archives()
        self.assertIn(TAG, self.verify("v99.0.0", valid=False))
        web = self.dist / f"ReNMR-{TAG}-web.zip"
        extra = self.dist / "unrelated.zip"
        extra.write_bytes(web.read_bytes())
        self.assertIn(extra.name, self.verify(valid=False))
        web.unlink()
        extra.unlink()
        self.assertIn(web.name, self.verify(valid=False))
        web.write_bytes(b"partial download")
        self.assertIn(web.name, self.verify(valid=False))
        self.assertFalse((self.dist / "SHA256SUMS").exists())

    def test_workflows_and_notes_match_the_packages(self):
        workflow = ROOT / ".github/workflows"
        release = yaml.load((workflow / "release.yml").read_text(), Loader=yaml.BaseLoader)
        jobs = release["jobs"]
        self.assertEqual({x["platform"] for x in jobs["build"]["strategy"]["matrix"]["include"]},
                         PLATFORMS)
        self.assertIn("checks", jobs["build"]["needs"])
        self.assertEqual(jobs["checks"]["uses"], "./.github/workflows/checks.yml")
        self.assertIn("verify", jobs["publish"]["needs"])
        self.assertIn("refs/tags/v", jobs["publish"]["if"])
        self.assertEqual(release["permissions"], {"contents": "read"})
        self.assertEqual(jobs["publish"]["permissions"]["contents"], "write")
        self.assertIn("--draft", str(jobs["publish"]["steps"]))
        self.assertTrue((ROOT / f".github/release-notes/{TAG}.md").is_file())
        nightly = yaml.load((workflow / "nightly.yml").read_text(), Loader=yaml.BaseLoader)
        self.assertEqual(nightly["jobs"]["packages"]["uses"], "./.github/workflows/release.yml")
        self.assertIn("schedule", nightly["on"])

    def test_pages_is_read_only_on_pull_requests(self):
        pages = yaml.load((ROOT / ".github/workflows/pages.yml").read_text(), Loader=yaml.BaseLoader)
        self.assertIn("pull_request", pages["on"])
        self.assertEqual(pages["permissions"], {"contents": "read"})
        self.assertIn("refs/heads/main", pages["jobs"]["deploy"]["if"])
        self.assertIn("pull_request", pages["jobs"]["deploy"]["if"])
